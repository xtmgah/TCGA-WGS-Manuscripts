# Figure code

The scripts in [Rscripts](../Rscripts) call the same [R entry point](R/entrypoint.R) and [Python driver](python/run.py). The driver validates the compressed inputs, runs the statistics, draws the selected figures and writes a run manifest.

| Stage | Implementation |
| --- | --- |
| Numerical refits, Kaplan–Meier curves, multiple testing and density estimates | [revision_statistics.R](R/revision_statistics.R) |
| Gain-time permutations, ecDNA counts and cohort checks | [figure5_checks.py](python/figure5_checks.py) |
| Figures 1–4, clinical panels, ordering and shared styles | [astro_figures.py](python/astro_figures.py), [ordering_clinical.py](python/ordering_clinical.py), [figure_style.py](python/figure_style.py) |
| Figure 5 | [gbm_figure.py](python/gbm_figure.py) |
| Layout from editable exports and comparison with manuscript pages | [assemble_editorial.py](python/assemble_editorial.py), [editorial_review.py](python/editorial_review.py) |
| HTML reports | [reports.R](R/reports.R) |

For maintainers, [prepare_inputs.py](python/prepare_inputs.py) derives the analysis tables from the three checksum-pinned author archives. [package.py](python/package.py) builds separate code and request archives. See the [distribution review](../docs/DATA_DISTRIBUTION.md).
