# TCGA Pan-Glioma main figures

This folder contains the R scripts, Python plotting code and processed data for Figures 1–5 of the TCGA Pan-Glioma manuscript, revised December 1, 2026. The [five-page manuscript PDF](reference/main_figures.pdf) shows the figures in that revision. To explore one figure, download its HTML report and open it in a browser. Each report includes the manuscript layout, caption and a separate redraw from the underlying analysis tables.

## Figures

| Figure | What it shows | Script | Notebook | Report |
| --- | --- | --- | --- | --- |
| 1 | Genomic event ordering and timing in 814 diffuse gliomas | [R](Rscripts/Fig1.R) | [R Markdown](Rscripts/Fig1.Rmd) | [HTML](Rscripts/Fig1.html) |
| 2 | TP53 allele evolution and survival in IDH-mutant astrocytoma | [R](Rscripts/Fig2.R) | [R Markdown](Rscripts/Fig2.Rmd) | [HTML](Rscripts/Fig2.html) |
| 3 | Driver alterations and chromothripsis across astrocytoma histories | [R](Rscripts/Fig3.R) | [R Markdown](Rscripts/Fig3.Rmd) | [HTML](Rscripts/Fig3.html) |
| 4 | Chromosome gain timing and survival across three glioblastoma histories | [R](Rscripts/Fig4.R) | [R Markdown](Rscripts/Fig4.Rmd) | [HTML](Rscripts/Fig4.html) |
| 5 | Mutational heterogeneity, ecDNA oncogenes and RNA states across glioblastoma histories | [R](Rscripts/Fig5.R) | [R Markdown](Rscripts/Fig5.Rmd) | [HTML](Rscripts/Fig5.html) |

The [captions](reference/main_figure_captions.txt) describe the panels. The [panel index](reference/panel_source_index.tsv) gives the cohort, analysis and source files for each panel.

## Reproduce the figures

Run these commands from the folder containing this README.

1. Set up R, Python and Pandoc following the [environment instructions](docs/ENVIRONMENT_VALIDATION.md). The December build was tested on Apple silicon with R 4.5.1 and Python 3.12.13.
2. Request the **December 1, 2026 figure bundle** from the corresponding authors. Git contains 36 aggregate tables. The bundle supplies 20 measurement tables and 103 editable manuscript components. See the [data request instructions](data/external/README.md).
3. Extract the bundle and run the figure scripts.

```sh
mkdir -p data/external
tar -xzf /path/to/panglioma-request-data-2026-12-01.tar.gz -C data/external
Rscript Rscripts/reproduce.R --check-inputs
Rscript Rscripts/reproduce.R --figures 1-5 --verify --render-reports
```

| Output | Location |
| --- | --- |
| Manuscript layout assembled from the editable components, individual pages and combined PDF | `outputs/manuscript_layout/` |
| Independent redraw of all 46 panels from measured values and model results, individual pages and combined PDF | `outputs/figures/` |
| Recomputed statistics and comparisons | `outputs/tables/` |
| Side-by-side comparisons, pixel differences and verification results | `outputs/verification/` and `outputs/run_manifest.json` |
| Standalone HTML reports | `Rscripts/Fig1.html` through `Rscripts/Fig5.html` |

Both combined PDFs are named `main_figures.pdf`. The reference PDF is used only for verification. To build Figure 3 alone, run `Rscript Rscripts/Fig3.R --verify`. To build directly from the numeric inputs without the editable components, add `--data-only`. Building a selection still requires all 56 tables because the analyses share statistical tests.

## Data and methods

The [input manifest](data/manifest.tsv) records the columns, provenance, distribution route and checksum of each table. The [data report](Rscripts/data_format.html) summarizes the inputs. You can check every public input before requesting the bundle with `Rscript Rscripts/reproduce.R --check-public-inputs`.

The scripts start from processed whole-genome and RNA analyses. They refit the documented statistical comparisons and use the saved results of expensive upstream analyses, including event-ordering fits, variant calling, expression analysis and gene-set enrichment. See the [reproduction scope](docs/REPRODUCTION_SCOPE.md), [statistical methods](docs/STATISTICAL_RECOMPUTATION.md) and [validation results](docs/VALIDATION.md).
