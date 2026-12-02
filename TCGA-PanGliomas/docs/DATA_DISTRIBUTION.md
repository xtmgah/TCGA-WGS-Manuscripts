# Data distribution

Git contains the analysis code, manuscript figures and captions, rendered reports, aggregate tables and release inventories. The [manifest](../data/manifest.tsv) records the classification of each numeric input. The [preparation script](../functions/python/prepare_inputs.py) specifies each projection from a named source table.

| Material | Route | Reason |
| --- | --- | --- |
| Group counts, prevalence, simulation draws from fitted models, fitted statistics, timing bins, differential-expression and pathway summaries | Git | Rows represent groups, model realizations, bins, genes or contrasts. |
| Timelines, clinical covariates, tumor measurements, alteration tracks, model rows, gene co-carriage and RNA-state assignments | Author request | Rows preserve patient- or tumor-level measurements or links even after removal of source identifiers. |
| Editable panel, heading and legend exports | Author request | Retained together as the source artwork for the December figures. The final manuscript pages and report previews are public. |
| Source archives and raw WGS/RNA data | Author-held | The release uses processed tables. Routine reproduction requires neither raw reads nor the three source archives. |

The private bundle uses anonymous within-table tumor positions where the plotting or counting algorithm requires a link. Source barcodes, individual-level raw sequence calls and unrelated original metadata are excluded. Private bundle distribution is handled by the authors.

## Prepare a matching bundle

In a private working copy, run the exporter with the directory containing the three [version-pinned archives](../data/source_archives.json) and the directory containing the manuscript component PDFs. The exporter projects the numeric tables and copies only the components named in the layout inventory.

```sh
python functions/python/prepare_inputs.py /path/to/source-archives --editorial-dir /path/to/main_figure_panels
python functions/python/package.py
```

The packager verifies input digests and writes the public code archive, the private request archive and their checksums under `.local/bundles/`. For release review, the public archive should have the same file list as the project's tracked files. The request archive contains only `files/*.tsv.gz` and `editorial/*.pdf`.
