# Request the December figure inputs

Contact the corresponding authors listed in the manuscript and request **TCGA Pan-Glioma Figures 1–5, December 1, 2026**, archive `panglioma-request-data-2026-12-01.tar.gz`. The authors retain the files privately on Box and/or Biowulf and handle requests under the applicable permissions. Git is the only public distribution location.

Extract the archive from the folder containing the project README.

```sh
mkdir -p data/external
tar -xzf /path/to/panglioma-request-data-2026-12-01.tar.gz -C data/external
Rscript Rscripts/reproduce.R --check-inputs
```

Extraction creates `files/` (20 numeric tables) and `editorial/` (103 publication components). For a build using only the 20 numeric tables and the public inputs, use `--data-only` with both the input check and figure command. Both private directories and generated outputs are excluded from Git. The earlier figure bundle contains different cohorts and cannot reproduce this revision.
