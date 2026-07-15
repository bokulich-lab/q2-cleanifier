# q2-cleanifier

A [QIIME 2](https://qiime2.org) community plugin developed by Michal Ziemski (mziemski@ethz.ch).

This project will expose [Cleanifier](https://gitlab.com/rahmannlab/cleanifier) contamination-removal workflows as typed, provenance-tracked QIIME 2 actions.

## Actions

- `fetch-index` downloads an official probabilistic, exact, or ribosomal index.
- `build-index` builds a custom index from `FeatureData[Sequence]`.
- `filter-reads` filters either `SampleData[SequencesWithQuality]` or
  `SampleData[PairedEndSequencesWithQuality]` and preserves the input type.
  It always returns both the retained reads and the reads classified as
  contaminants. The action is a QIIME 2 pipeline that partitions samples for
  execution through the configured Parsl executor. Use `--parallel` or
  `--parallel-config` to enable parallel execution; `num_partitions` controls
  the number of independently scheduled filtering jobs.

Both index actions return the custom `CleanifierIndex` artifact class. Its
directory format stores a normalized `index.info` file together with exactly
one `index.filter` (probabilistic) or `index.hash` (exact) data file.

## Test data

The tiny synthetic reference and read set in
`q2_cleanifier/tests/data/human-readable/` is kept as plain FASTA/FASTQ so the
host-like, microbial, expected retained, and expected excluded reads can be
inspected directly.
Equivalent compressed fixtures exercise QIIME 2's single-end and paired-end
directory formats; unit tests mock Cleanifier itself and never access the
network or run the external executable.

## Development installation

Create a fresh environment from `environment-files/q2-cleanifier-qiime2-tiny-dev.yml`, install this repository with `make install`, refresh QIIME 2's cache with `qiime dev refresh-cache`, and inspect the plugin with `qiime cleanifier --help`.

`q2-cleanifier` is a community plugin and is not maintained by the QIIME 2 core development team.
