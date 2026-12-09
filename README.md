# LongPlex linked dataset XML builder

Version 1.0.0 · Python 3.9 or later · standard library only

`build_longplex_dataset.py` takes LongPlex's per-sample `ConsensusReadSet` XMLs
and a native PacBio XML describing their source pool. It writes one new combined
dataset and an enriched copy of every child dataset. Parent and child references
are generated together, with consistent UUIDs and biological sample names.

The source metadata pattern comes from the supplied PacBio SMRT Link 25.3
`m21235_260519_163855.hifi_reads.consensusreadset.xml` and its `bc2010` child.
The integration targets LongPlex's `feat/create-sample-xml` branch, inspected at
commit `5d169894101549943998241ce3f0a858710d7b52` (pipeline version 3.8).

## First use with bc2010

### 1. Produce the per-sample XMLs

Run the LongPlex branch with your normal inputs/profile and add:

```bash
--create_sample_xml true
```

Use the existing Nextflow `-resume` setup if the work/cache files are retained.
Matching upstream tasks can be reused; the new sample XML tasks must run.
The current branch recalculates read lengths using 64-bit integers. Use its
fresh sample XMLs, rather than the old combined XML with a negative total.

Expected inputs include:

```text
<output>/bc2010/xml/per_sample/bc2010.A01.consensusreadset.xml
<output>/bc2010/xml/per_sample/bc2010.A02.consensusreadset.xml
```

There should be one input XML per sample that you want in the combined dataset.
The builder does not silently omit a supplied sample. If a sample has no XML,
it cannot discover that sample from the other XMLs; check the input file count.

### 2. Build the final bundle

Extract this package and run from its directory. Set these two paths to the
locations on your Linux server:

```bash
longplex_out="/tmp/test_out"
source_xml="/absolute/path/m21235_260519_163855.hifi_reads.bc2010.consensusreadset.xml"

python3 build_longplex_dataset.py \
    --source-xml "$source_xml" \
    --pool-id bc2010 \
    --sample-xmls "$longplex_out"/bc2010/xml/per_sample/*.consensusreadset.xml \
    --output-dir "$longplex_out/bc2010/xml/linked" \
    --name "bc2010 (combined)" \
    --check-files
```

`--source-xml` supplies collection/run metadata only. The original source BAMs
do not need to be present for that purpose. Counts and BAM/index membership
come from the sample XMLs.

`--check-files` checks that the referenced local sample BAMs, indexes, and any
sample-specific supplemental files exist. It does not read their records or
verify index contents. Omit it when constructing XMLs on a machine that cannot
see the final paths, then run the check on the SMRT Link host before import.

Choose a new or empty output directory. Each build generates fresh dataset
UUIDs. To revise a candidate, use a new directory such as `linked_v2`; the
builder refuses to overwrite a populated directory.

For 17 inputs, the result consists of:

| File | Purpose |
|---|---|
| `linked/bc2010.combined.consensusreadset.xml` | The combined parent to use for the first import test. |
| `linked/per_sample/*.consensusreadset.xml` | Seventeen enriched child copies, one per input sample XML. |
| `linked/manifest.json` | Persistent sample names, UUIDs, counts, BAM membership, and input provenance. |

The original sample XMLs and BAMs are not changed. The new child XMLs are the
ones linked by the new parent; do not substitute the original children under
`xml/per_sample/` when testing this relationship.

### 3. Validate and import

You can recheck a completed bundle without changing it:

```bash
python3 build_longplex_dataset.py \
    --validate "$longplex_out/bc2010/xml/linked" \
    --check-files
```

Use your established SMRT Link import command with this XML as its input:

```text
/tmp/test_out/bc2010/xml/linked/bc2010.combined.consensusreadset.xml
```

Keep the complete `linked/` directory together. Child XML references are relative
to the parent; BAM/index paths are absolute and continue to point to the existing
data. If you move the bundle to a different host, those BAM/index paths must
still be accessible there.

The module validates the XML relationships and counts locally. Successful
SMRT Link registration and display of 17 navigable secondary sample members
must be checked by importing this generated bundle into your installation.
No live SMRT Link import was available during development.

## How metadata and membership are represented

For the combined parent:

1. Main external resources are the union of the children's BAM resources.
2. Each BAM has a nested reference to its enriched child XML and child UUID.
3. Counts are summed from the sample XMLs using Python integers.
4. Biological sample names are included at dataset level and under the copied
   collection's `WellSample`, with matching content in both scopes.
5. `Provenance/ParentDataSet` identifies the native source pool dataset.

For each child:

1. Its BAM/index resources and counts are retained from its input sample XML.
2. It receives a new dataset UUID, matching the parent's reference.
3. Its biological sample lists contain exactly its own sample.
4. `Provenance/ParentDataSet` identifies the new combined parent.
5. Original collection metadata is retained except for the scoped biological
   sample list. In particular, the original collection UUID, movie, instrument,
   run, loading well, `TotalSamples`, and `ConsensusReadSetRef` are preserved.

Dataset-level `BioSamples` is supported by the published schema; the
collection-level location follows the supplied native parent/child files.
They describe two metadata scopes, not duplicate sets of reads.

The source pool's whole fail-read BAM and reports are not copied into each
sample. Supplemental resources already present in an individual input sample
XML are retained and their relative paths are resolved correctly.

This first version accepts one pool from one source collection per call. The
Nextflow process runs one such call per pool, so it supports multiple pools
without mixing their source metadata.

## Sample names

The default sample name is the input XML's root `Name`. LongPlex assigns that
from `sample_ID`, including any `--rename_map` changes. If `Name` is absent, the
input filename stem is used.

To override names explicitly, supply JSON instead of `--sample-xmls`:

```json
{
  "samples": [
    {
      "sample_id": "Isolate_1",
      "xml": "/tmp/test_out/bc2010/xml/per_sample/bc2010.A01.consensusreadset.xml"
    },
    {
      "sample_id": "Isolate_2",
      "xml": "/tmp/test_out/bc2010/xml/per_sample/bc2010.A02.consensusreadset.xml"
    }
  ]
}
```

Use `--samples-json samples.json`. Relative XML paths in that JSON are resolved
from the JSON file's directory. The input XML basename is retained for the child
output filename even when the biological sample name is overridden.

The combined dataset's display name is independent: set it with `--name`.

## Secondary barcode metadata

By default the builder adds biological sample names without fabricating
`DNABarcode` entries. The published sample schema allows that element to be
omitted. It does not copy the original `bc2010--bc2010` barcode to all 17
secondary samples, because that would not describe their secondary identities.

When a verified mapping is available, pass `--barcode-map mapping.csv`. Its
columns are:

```csv
sample_id,barcode_name
```

Add one row per genuine barcode name/pair assigned to a sample. Multiple rows
for a sample are supported because LongPlex can merge different secondary
barcode-call cases into a well's BAM. When supplied, the map must cover all
samples in this call, and a barcode name cannot be assigned twice. Names must
match the sample identifiers after any renaming.

The builder associates each supplied barcode with the new child dataset UUID
in both parent and child metadata, following the native UUID convention. It
does not validate barcode sequences or rewrite BAM `bc` / `@RG` tags. Those
assignments must come from the real LongPlex data; numeric BAM barcode indexes
must not be treated as names without their actual barcode catalogue.

**Remaining import question:** public schemas and the native example establish
valid sample fields and the observed dataset links. They do not prove that the
installed SMRT Link importer will expose secondary demultiplexed children
without `DNABarcodes`. The first import tests that behavior. If it requires
barcode associations, the optional mapping input supports them without changing
the builder architecture.

## Input and output checks

The builder rejects:

- missing or negative counts, including the old overflowed total;
- inconsistent zero read/base counts;
- empty sample lists;
- duplicate sample identifiers, child filenames, or BAM membership;
- missing PBI references or missing index paths;
- nonempty read filters, whose metadata could describe a different read scope;
- a source XML with zero or multiple collections;
- a nonempty output directory.

It checks the complete bundle before publishing the directory: parent/child
UUID links, source provenance, biological sample scopes, supplied barcode
names/UUIDs, BAM membership, and sum of child counts. These checks do not read
BAM sequences or independently recalculate each input XML's count.

Because the children are already physically separated BAM files, no barcode
filter is added to select their reads. A filter based on the outer pool's barcode
would not distinguish the 17 samples.

## Nextflow integration

See [nextflow/INTEGRATION.md](nextflow/INTEGRATION.md) for the separate process,
the metadata CSV, and exact edits to the inspected LongPlex branch.

The new process consumes `CREATE_SAMPLE_XML.out.xml`. It replaces the existing
combined dataset call. The current branch's generator is named
`bin/create_xml.py`; keep it because the per-sample process still uses it.
If your local version calls its combined-only helper `create_combined_xml.py`,
replace that combined stage with the new process.

The new process does not apply the old blanket `ResourceId` substitution. Such a
substitution would redirect child XML paths into the BAM directory.

## Python API

```python
from pathlib import Path
from build_longplex_dataset import build_dataset

manifest = build_dataset(
    source_xml=Path("native.bc2010.consensusreadset.xml"),
    pool_id="bc2010",
    sample_xmls=sorted(Path("sample_xmls").glob("*.consensusreadset.xml")),
    output_dir=Path("linked"),
    name="bc2010 (combined)",
)
```

## Verification

Run the included focused tests with:

```bash
python3 -m unittest discover -s tests -v
```

The fixtures use synthetic counts and reduced native metadata. They are test
inputs, not substitutes for the actual per-sample XMLs. Development also checked
the real builder through Nextflow 25.10.4 with the supplied native source XML,
including staging, publication, and a total of 3,300,000,000 bases.

## Primary references

- LongPlex inspected branch: https://github.com/seqwell/LongPlex/tree/5d169894101549943998241ce3f0a858710d7b52
- PacBio sample schema (`DNABarcodes` optional): https://pacbiofileformats.readthedocs.io/en/13.1/xsd/PacBioSampleInfo.html
- PacBio dataset schema (sample scopes and `ParentDataSet`): https://pacbiofileformats.readthedocs.io/en/13.1/xsd/PacBioDatasets.html
- PacBio base schema (barcode/demultiplexed-dataset UUID relationship): https://pacbiofileformats.readthedocs.io/en/13.1/xsd/PacBioBaseDataModel.html
- Nextflow caching and resume: https://www.nextflow.io/docs/stable/cache-and-resume.html

The public 13.1 schemas predate the supplied 25.3 XMLs. This package follows the
observed native resource/reference pattern and performs explicit consistency
checks; it does not claim full validation against a matching 25.3 XSD bundle.
