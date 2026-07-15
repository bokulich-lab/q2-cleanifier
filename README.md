# q2-cleanifier

A [QIIME 2](https://qiime2.org) community plugin developed by Michal Ziemski (mziemski@ethz.ch).

This project will expose [Cleanifier](https://gitlab.com/rahmannlab/cleanifier) contamination-removal workflows as typed, provenance-tracked QIIME 2 actions.

## Development installation

Create a fresh environment from `environment-files/q2-cleanifier-qiime2-tiny-dev.yml`, install this repository with `make install`, refresh QIIME 2's cache with `qiime dev refresh-cache`, and inspect the plugin with `qiime cleanifier --help`.

`q2-cleanifier` is a community plugin and is not maintained by the QIIME 2 core development team.
