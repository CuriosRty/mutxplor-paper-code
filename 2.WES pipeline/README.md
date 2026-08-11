# WES validation workflow

These scripts record the matched whole-exome sequencing workflow used to
construct and filter the validation truth set described in the MutXplor
manuscript. They are paper-reproduction scripts rather than part of the
four-step MutXplor inference workflow.

The manuscript reports BWA-MEM v0.7.17-r1188 and GATK v4.1.8.0. Use compatible
versions of samtools and the GRCh38 resources required by the selected GATK
workflow.

## Configuration

Copy the example configuration and replace every placeholder:

```bash
cp config.example.sh config.sh
```

`config.sh` is ignored by Git so local paths are not committed. Alternatively,
set `MUTXPLOR_WES_CONFIG` to another configuration file.

## Scripts

Preprocess one WES sample:

```bash
bash 1.pre_gatk.sh SAMPLE_ID
```

Complete the post-calling Mutect2 filtering workflow:

```bash
bash 2.gatk_mutect.sh COHORT TUMOR_ID NORMAL_ID SAMPLE_ID
```

The second script expects the eight interval-level Mutect2 BAM, VCF, F1R2, and
statistics files referenced in the script to have already been generated.
Review all resource paths and memory settings before execution.
