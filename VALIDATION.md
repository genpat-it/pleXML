# Validation record

Builder version: **1.0.0**

## Python regression checks

Command, from the package directory:

```bash
python3 -m unittest discover -s tests -v
```

Result: **24 tests passed**.

The tests exercise the observable dataset relationships and failure cases:

- totals above 2,147,483,647 bases;
- agreement of parent totals, child totals, and the manifest;
- forward parent-to-child XML references and child-to-parent provenance;
- original source-pool provenance and original collection identifiers;
- matching sample names and genuine barcode mappings at both metadata scopes;
- copying of collection metadata, including default XML namespaces;
- preservation of input XML bytes;
- rebasing of relative BAM and PBI paths;
- explicit sample naming through a JSON manifest;
- rejection of duplicate samples/BAMs/output filenames, missing index paths,
  missing or negative counts, nonempty filters, multiple source collections,
  incomplete metadata, and existing nonempty output directories;
- detection of altered parent references, barcode mappings, and totals by
  `--validate`.

The synthetic BAM/PBI fixture paths contain placeholder files. These checks do
not inspect reads or verify actual PBI content.

## Nextflow process check

The supplied process was executed with **Nextflow 25.10.4**, the actual Python
builder, two valid sample XML fixtures, and the supplied native `bc2010` XML.
The optional barcode map was omitted for this real-builder check.

The published output bundle passed `--validate`. Assertions confirmed:

- two sample datasets and their parent links;
- a summed total of **3,300,000,000 bases** and **310,000 reads**;
- preservation of the original `m21235_260519_163855` collection context;
- absolute BAM paths still referring to the original input locations;
- relative child XML references resolving after Nextflow publication.

Separate process/input-wiring checks covered two pools, optional barcode-map
staging, literal handling of quoted dataset names, and a missing-metadata-pool
error. These wiring checks used a stub; the real-builder check above is the
evidence for the end-to-end XML stage.

## What remains to be verified on the user's server

The actual 17 refreshed sample XMLs and their BAM/PBI data were not available
during implementation. Therefore no real `bc2010` output counts were invented,
and no final 17-sample XML bundle or live SMRT Link import is claimed here.

After the user generates the sample XMLs, the delivered module can produce and
validate that real bundle. The subsequent SMRT Link import must establish
whether the installed service registers and displays all 17 samples as linked
members with the default name-only biological sample metadata. Verified
secondary barcode associations can be supplied through `--barcode-map` if
needed.
