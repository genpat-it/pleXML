# Add the linked XML stage to LongPlex

These integration instructions target `seqwell/LongPlex`, branch
`feat/create-sample-xml`, commit
`5d169894101549943998241ce3f0a858710d7b52` (pipeline version 3.8).
They replace the old **combined** XML call and keep LongPlex's existing
per-sample XML generation.

The stage takes the sample XMLs emitted by LongPlex's `CREATE_SAMPLE_XML` process. Their BAM/index paths must refer to the published files.

## 1. Install PleXML and the Nextflow module

Build the package from this checkout and install the Python 3.13 Conda environment as described in the [installation instructions](../README.md#installation). The environment prefix must be accessible to every node running this process.

Copy `nextflow/build_longplex_dataset.nf` to `LongPlex/modules/build_longplex_dataset.nf`. The process runs the installed `pleXML.py build` command.

## 2. Provide source metadata for each pool

Create a separate CSV, for example `dataset_metadata.csv`:

```csv
pool_ID,source_xml
bc2010,/absolute/path/m21235_260519_163855.hifi_reads.bc2010.consensusreadset.xml
```

For multiple pools, add one row per pool. This new file is separate from the
existing `--pool_sheet`; the original pool sheet and its schema stay unchanged.
Each source XML must describe the original acquisition for that pool.

Two optional columns are supported by the integration snippet:

| Column | Meaning |
|---|---|
| `dataset_name` | Parent dataset display name; defaults to `<pool_ID> (combined)`. |
| `barcode_map` | Path to a per-pool CSV or TSV of genuine secondary barcode assignments, using `sample_id,barcode_name`. Leave empty when unavailable. |

Use absolute paths for `source_xml` and `barcode_map`. A barcode map must contain
the samples from its own pool; do not reuse an unrelated pool's mappings. Sample
IDs in that map must match the IDs actually emitted by LongPlex, including any
`--rename_map` changes. The default does not fabricate barcode names.

## 3. Update the process imports in `main.nf`

Remove this import, which was only needed for the old combined call:

```groovy
include { CREATE_XML } from './modules/create_xml.nf'
```

Keep the existing per-sample alias and add the new module:

```groovy
include { CREATE_XML as CREATE_SAMPLE_XML } from './modules/create_xml.nf'
include { BUILD_LONGPLEX_DATASET } from './modules/build_longplex_dataset.nf'
```

## 4. Replace the old XML block inside `workflow`

Replace the entire block that groups `MERGE_READS.out.bam_w_index`, calls
`CREATE_XML(ch_grouped_by_pool)`, and conditionally calls `CREATE_SAMPLE_XML`,
with the following:

```groovy
if (params.create_sample_xml.toString().toLowerCase() != 'true') {
    error 'The linked XML stage requires --create_sample_xml true'
}
if (!params.plexml_env) {
    error 'Supply --plexml_env with the absolute path of the installed PleXML Conda environment'
}
if (!params.dataset_metadata_sheet) {
    error 'Supply --dataset_metadata_sheet with one source XML per pool'
}

def metadata_sheet = file(params.dataset_metadata_sheet, checkIfExists: true)
def ch_source_xmls = Channel
    .fromPath(metadata_sheet, checkIfExists: true)
    .splitCsv(header: true, strip: true)
    .map { row ->
        def pool_id = row.pool_ID?.trim()
        def source = row.source_xml?.trim()
        if (!pool_id || !source) {
            error 'dataset_metadata_sheet requires non-empty pool_ID and source_xml'
        }
        if (!(pool_id ==~ /[A-Za-z0-9]+/)) {
            error "Invalid pool_ID in dataset_metadata_sheet: ${pool_id}"
        }
        if (!source.startsWith('/')) {
            error "source_xml must be an absolute local path for pool ${pool_id}"
        }
        def barcode_path = row.barcode_map?.trim()
        if (barcode_path && !barcode_path.startsWith('/')) {
            error "barcode_map must be an absolute local path for pool ${pool_id}"
        }
        def source_xml = file(source, checkIfExists: true)
        def barcode_map = barcode_path ? file(barcode_path, checkIfExists: true) : []
        tuple(pool_id, source_xml, barcode_map, row.dataset_name?.trim() ?: "${pool_id} (combined)")
    }

CREATE_SAMPLE_XML(MERGE_READS.out.bam_w_index)

def ch_sample_xmls = CREATE_SAMPLE_XML.out.xml
    .map { meta, xml ->
        def files = xml instanceof List ? xml : [xml]
        if (files.size() != 1) {
            error "Expected one sample XML for ${meta.sample_ID}; received ${files.size()}"
        }
        tuple(meta.pool_ID, meta.sample_ID.toString(), files[0])
    }
    .groupTuple(by: 0)
    .map { pool_id, sample_ids, sample_xmls ->
        // Keep sample IDs and XML files paired while making ordering reproducible.
        def entries = (0..<sample_ids.size()).collect { i ->
            [sample_ids[i], sample_xmls[i]]
        }.sort { a, b -> a[0] <=> b[0] }
        tuple(pool_id, entries.collect { it[0] }, entries.collect { it[1] })
    }

def ch_linked_inputs = ch_sample_xmls
    .join(ch_source_xmls, failOnDuplicate: true, failOnMismatch: true)
    .map { pool_id, sample_ids, sample_xmls, source_xml, barcode_map, dataset_name ->
        tuple([pool_ID: pool_id, dataset_name: dataset_name],
              sample_ids, sample_xmls, source_xml, barcode_map)
    }

BUILD_LONGPLEX_DATASET(ch_linked_inputs)
```

The join reports duplicate pool metadata, missing source metadata, and source
metadata for a pool with no generated sample XMLs. It does not silently drop
unmatched pools. Give this metadata sheet exactly the pools being processed.

Consume `BUILD_LONGPLEX_DATASET.out.parent` or `.out.bundle` for any later
Nextflow process. Do not have a later process read the asynchronous `publishDir`
copy as its input.

## 5. Add the configuration

Add these parameters inside the existing `params` block in `nextflow.config`:

```groovy
dataset_metadata_sheet = null
plexml_env = null
```

Keep the existing `CREATE_SAMPLE_XML` configuration. Add the following selector
inside the existing `process` block:

```groovy
withName: BUILD_LONGPLEX_DATASET {
    cpus = 1
    memory = '1 GB'
    conda = params.plexml_env
    publishDir = [
        path: { "${params.output}/${meta.pool_ID}/xml" },
        pattern: 'linked',
        mode: 'copy'
    ]
}
```

The old `withName: CREATE_XML` configuration can be removed once the old combined
process is no longer imported or called. Keep `modules/create_xml.nf` and
`bin/create_xml.py`: the per-sample alias still needs them.

Use the LongPlex Conda profile. The process selector assigns the PleXML environment to this stage even when the profile sets a pipeline-wide Conda environment.

## 6. Register the new parameters in `nextflow_schema.json`

Add these properties beside `pool_sheet`, `output`, `rename_map`, and
`create_sample_xml` under `$defs.input_output_options.properties`:

```json
"dataset_metadata_sheet": {
    "description": "CSV mapping each pool_ID to its native source dataset XML.",
    "type": "string",
    "format": "file-path",
    "mimetype": "text/csv",
    "pattern": "^\\S+\\.csv$"
},
"plexml_env": {
    "description": "Absolute path of the installed PleXML Conda environment on the compute nodes.",
    "type": "string",
    "format": "directory-path"
}
```

Add `"dataset_metadata_sheet"` and `"plexml_env"` to the same section's `required` array. The
workflow snippet checks the CSV columns and absolute paths itself; no change to
`schemas/input_schema.json` is needed.

## 7. Run with the new options

Activate the environment with `conda activate plexml`. Run the modified **local** LongPlex checkout with your usual inputs and the following options:

```bash
-profile conda \
--plexml_env "$CONDA_PREFIX" \
--create_sample_xml true \
--dataset_metadata_sheet /absolute/path/dataset_metadata.csv
```

Use `-resume` with the original Nextflow work directory to reuse tasks whose
inputs, scripts, and execution settings still match the cache. Newly added XML
tasks run normally; changing more of the pipeline can invalidate other tasks.

For `bc2010`, the final import candidate is:

```text
<output>/bc2010/xml/linked/bc2010.combined.consensusreadset.xml
```

Its child XMLs and manifest are published alongside it as a complete directory:

```text
<output>/bc2010/xml/linked/per_sample/*.consensusreadset.xml
<output>/bc2010/xml/linked/manifest.json
```

The child XML references are relative to the parent, so publishing the complete
`linked/` directory preserves the parent–child paths. The original published
BAM/index paths are retained. The module does not run the old global `ResourceId`
substitution, which would incorrectly redirect child XMLs into `merged_bam/`.

Validate the produced bundle and test the parent import with your established
SMRT Link import command. XML structural consistency can be checked locally;
recognition of the 17 secondary samples as linked GUI members must be verified
against the installed SMRT Link service.
