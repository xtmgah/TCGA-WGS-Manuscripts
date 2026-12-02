# Reproduction scope

The [panel index](../reference/panel_source_index.tsv) identifies the analysis and denominator for each of the 46 lettered panels in the December manuscript. Figure 1a, for example, includes four event orderings within a single lettered panel.

| Figure | Panels | Scope |
| --- | --- | --- |
| 1 | a–g | Ordering-score distributions and prevalence, group composition, chromosome/WGD timing, chronology, substitution shares and paired model-selection differences. |
| 2 | a–h | Astrocytoma orderings, survival, chromosome timing, MRCA and diagnosis ages, ordered-event frequencies and TP53 copy dosage. |
| 3 | a–k | Driver and regional copy-number calls, TERT, telomere length, structural variants, chromothripsis, standardized effects, differential expression and Hallmark enrichment. |
| 4 | a–e | Three glioblastoma orderings, survival, relative ordering of driver events and 7p gain, and chromosome/WGD timing. |
| 5 | a–o | Gain timing and heterogeneity, allele-specific and total copy-number alteration, ploidy, amplicon classes, ecDNA oncogenes, EGFR and RNA phenotypes. |

The numeric build draws all panels from processed measurements, model realizations or saved aggregate results. Its native plotting system determines spacing, annotation formatting and typography. The second build assembles the editable publication components, including separate legends and panel labels, at manuscript coordinates. The supplied five-page PDF is the comparison target.

Upstream WGS/RNA processing, Plackett–Luce fits, molecular timing inference, differential expression and GSEA are outside this plotting workflow. For example, the Fig. 3 volcano plot uses 49,889 gene-level rows and Fig. 3k uses selected saved enrichment results. See the [statistical recomputation record](STATISTICAL_RECOMPUTATION.md) for analyses that are refitted.
