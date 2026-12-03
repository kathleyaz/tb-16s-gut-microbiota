# data/

Nothing in this folder is tracked by git, apart from this file and
`metadata_example.csv`.

Place here, locally:

- `fastq/` - demultiplexed paired-end reads, `<SampleID>_1.trim.fastq.gz` and
  `<SampleID>_2.trim.fastq.gz`. The sample name is everything before the first `_`.
- `silva/` - the SILVA 138.2 training sets used by DADA2:
  `silva_nr99_v138.2_toGenus_trainset.fa.gz` and `silva_v138.2_assignSpecies.fa.gz`
  (download from https://zenodo.org/communities/dada2).
- `metadata.xlsx` - one row per sample. Required columns are shown in
  `metadata_example.csv`; `SampleID` must match the FASTQ sample names.

Participant-level data are not distributed with this repository
(see *Data availability* in the main README).
