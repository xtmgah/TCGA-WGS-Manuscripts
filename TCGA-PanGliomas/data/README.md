# Figure inputs

The [manifest](manifest.tsv) is the inventory of all 56 compressed tab-delimited analysis tables. Each row records a stable lookup name, tier, package-relative path, row count, column names, compressed byte count, SHA-256 digest and source within the December supplementary archives. The [panel index](../reference/panel_source_index.tsv) connects the source analyses to individual panels.

- `processed/files/` contains the 36 aggregate tables distributed with the code, including model realizations, timing distributions, cohort summaries, fitted statistics, expression contrasts and pathway scores.
- `external/files/` holds 20 author-request tables with individual observations or tumor-level calls. Anonymous integer positions preserve the display order in Figure 3 and within-tumor gene associations in Figure 5.
- `external/editorial/` holds 103 separate editable panel, heading and legend PDFs. Their names, positions and SHA-256 digests are in the [layout inventory](../functions/styles/editorial_layout.json).

The [data-format report](../Rscripts/data_format.html) lists table dimensions. See the [request instructions](external/README.md) and [distribution review](../docs/DATA_DISTRIBUTION.md) for access.
