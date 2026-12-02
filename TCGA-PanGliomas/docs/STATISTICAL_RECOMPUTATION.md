# Statistical recomputation

The [R analysis](../functions/R/revision_statistics.R) compares refitted results with the fixed December source tables. It records the number of values and maximum absolute difference for every comparison in `outputs/tables/statistics_checks.tsv`. All builds perform these checks.

- For Figures 2 and 4, the scripts regenerate Kaplan–Meier curves, log-rank tests and adjusted Cox estimates, confidence intervals and P values. The figure-specific risk windows affect the display; the tests use the full follow-up. The TP53 model is fit using the uncapped copy numbers.
- Pairwise Wilcoxon tests for chronology and diagnosis use each original cohort and adjust within each family and endpoint. Figure 3 uses its full 29-test correction family and a separate 12-feature family for standardized effects.
- Ordering percentages are counted directly from 1,000 fitted realizations per group. The checks cover 13 archived astrocytoma comparisons and 15 glioblastoma comparisons, including the absent 17p events. Figure 4d gives 357/1,000 for 7q before the EGFR-region gain in GBM-1.
- Figure 5a repeats 10,000 bootstrap draws per group and 19,999 permutations per contrast from the original seed. The scripts check the sample counts, effects, intervals, permutation P values and the three corrected q values.
- MATH, subclonal SNV fraction and allele-specific CNA use the original fitted covariates and HC3 covariance. The six displayed subclonal/CNA pairwise tests are refitted. Their corrected values use the full 28-test family, retaining saved nominal P values for the other members. PGA, ploidy and EGFR comparisons are also recomputed.
- The [ecDNA checks](../functions/python/figure5_checks.py) reconstruct burden per tumor, 225 gene-by-group prevalence values, 18 pair-by-group prevalence values and 15 amplicon group/class summaries. The R code checks the full family of 51 one-versus-rest Fisher comparisons. The primary ecDNA cohort includes tumors with zero selected oncogenes.
- The RNA-state likelihood-ratio test compares center- and purity-adjusted multinomial models with and without GBM group, using 211 matched samples. The check compares the log-transformed P value with the saved fit.

The group-level substitution summaries, timing-bin distributions, expression contrasts, enrichment scores and fusion-class counts are plotted from saved analysis outputs. The [source index](../reference/panel_source_index.tsv) identifies the originating analyses.
