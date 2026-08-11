# De-identified example data

This directory contains a small, de-identified scRNA-seq BAM example, its index, cell-group annotations, and reference outputs for the four-step MutXplor workflow. The files are intended for installation checks and workflow inspection; they are not a benchmark cohort and should not be used to estimate model accuracy.

Before public release, sample and read-group fields were set to generic example values. Sequencing-instrument, run, flow-cell, and tile coordinates in read names were replaced deterministically with pseudonyms of the form `ExampleRead000001`. The private mapping to the original read names is not distributed. The BAM indices were regenerated after this replacement, and whole-file plus random-region queries were verified against the original coordinate-sorted records. The derived Step 2, Step 3, and Step 4 files use the same pseudonymous read names.

The project owner has confirmed that these example BAM/BAI files and their derived outputs may be distributed publicly for third-party download. The repository does not include the external GRCh38 FASTA, GATK Panel of Normals, or RNA-editing resource required to rerun the example; see the [core workflow documentation](../README.md#required-inputs).

Fresh workflow output is written to `test_run/` by default. The checked-in `test_output/` directory is a reference snapshot and should not be overwritten.
