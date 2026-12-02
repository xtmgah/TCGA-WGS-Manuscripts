"""Author-side export from the three December supplementary source-data archives.

Run in a private workspace. Only the explicit aggregate table projections below enter
data/processed. Measurement rows remain in data/external even after removing IDs.
"""

import argparse
import gzip
import hashlib
import json
import re
import shutil
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
REVISION = "2026-12-01"
PRIVATE = "external"
PUBLIC = "processed"


def export(archives):
    packages = {}
    expected = json.loads((ROOT / "data/source_archives.json").read_text())
    for number in (1, 2, 3):
        (file,) = archives.glob(f"Supplementary_Data_{number}_*.zip")
        if hashlib.sha256(file.read_bytes()).hexdigest() != expected.get(file.name):
            raise ValueError(f"Unexpected December source archive: {file.name}")
        packages[f"Data{number}"] = zipfile.ZipFile(file)
    manifest = []

    def read(path):
        archive = packages[path.split("/")[0]]
        with archive.open(path) as stream:
            return pd.read_csv(
                stream,
                sep="\t",
                compression="gzip" if path.endswith(".gz") else None,
                low_memory=False,
                float_precision="round_trip",
                keep_default_na=False,
                na_values=["", "NA", "NaN"],
            )

    def save(name, data, tier, source):
        assert (
            data.columns.is_unique
            and len(data)
            and name not in [r["id"] for r in manifest]
        )
        location = f"data/{tier}/files/{name}.tsv.gz"
        destination = ROOT / location
        destination.parent.mkdir(parents=True, exist_ok=True)
        content = data.to_csv(index=False, sep="\t").encode()
        if re.search(rb"TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}|/Users/|/gpfs/", content, re.I):
            raise ValueError(f"Unexpected identifier in {name}")
        packed = gzip.compress(content, compresslevel=9, mtime=0)
        destination.write_bytes(packed)
        manifest.append(
            dict(
                id=name,
                tier=tier,
                path=location,
                rows=len(data),
                columns=",".join(data.columns),
                compressed_bytes=len(packed),
                sha256=hashlib.sha256(packed).hexdigest(),
                source=source,
            )
        )

    def project(name, path, columns, query=None, tier=PUBLIC):
        data = read(path)
        if query:
            data = data.query(query)
        save(name, data[columns.split()], tier, path)

    project(
        "events",
        "Data1/ordering/ordering_event_crosswalk.tsv",
        "panel display_index noevent event_type count n prevalence display display_label score_median score_q025 score_q975",
    )
    project(
        "draws",
        "Data1/ordering/ordering_realizations.tsv.gz",
        "panel noevent realization score",
    )
    project(
        "composition",
        "Data1/pooled_ordering/pooled_G3_subtype_composition.tsv",
        "PL_Group Subtype_Final n",
    )
    project(
        "bic",
        "Data1/within_subtype_ordering/paired_BIC_differences.tsv",
        "subtype G realization delta_vs_selected",
    )
    project(
        "spectra",
        "Data1/spectra/paired_substitution_shifts.tsv",
        "group category n mean_delta_pp ci_lower_pp ci_upper_pp",
        "group in ['ASTRO','OLIGO','GBM'] and category in ['C>T at CpG','T>C']",
    )
    project(
        "timing",
        "Data1/timing/timing_all_rates_values.tsv",
        "family group metric value",
        "acceleration == '2.5x'",
        PRIVATE,
    )
    project(
        "diagnosis",
        "Data1/timing/diagnosis_age_values.tsv",
        "family group age_at_diagnosis",
        tier=PRIVATE,
    )
    for key, path in [
        ("timing_q", "timing_pairwise_tests"),
        ("diagnosis_q", "diagnosis_age_tests"),
    ]:
        project(
            key,
            "Data1/timing/" + path + ".tsv",
            "family metric group1 group2 p_value q_BH",
            "mode == 'primary_2.5x'",
        )
    events = read("Data1/gain_timing/panel_f_pcawg_timing_events.tsv")
    assign = read(
        "Data1/within_subtype_ordering/phenotype_group_assignments.tsv"
    ).query("subtype=='ASTRO'")
    astro = events.query("Subtype_Final=='ASTRO'").merge(
        assign, on="Tumor_Barcode", validate="many_to_one"
    )
    astro["group"] = "ASTRO-" + astro.phenotype_group.astype(str)
    for number, data, group, den, source in [
        (
            1,
            events,
            "Subtype_Final",
            {"ASTRO": 263, "OLIGO": 148, "GBM": 401},
            "Data1/gain_timing/panel_f_pcawg_timing_events.tsv",
        ),
        (
            2,
            astro,
            "group",
            {"ASTRO-1": 172, "ASTRO-2": 91},
            "Data1/gain_timing/panel_f_pcawg_timing_events.tsv + Data1/within_subtype_ordering/phenotype_group_assignments.tsv",
        ),
        (
            4,
            read("Data3/gain_timing/gbm_dn3_pcawg_timing_pie_events.tsv"),
            "Evo_Group",
            {"DN1": 160, "DN2": 134, "DN3": 105},
            "Data3/gain_timing/gbm_dn3_pcawg_timing_pie_events.tsv",
        ),
    ]:
        data = data.rename(columns={group: "group"}).copy()
        data["bin"] = np.minimum(99, np.floor(data.time * 100)).astype(int)
        valid = (
            data.groupby(["group", "category"])
            .Tumor_Barcode.nunique()
            .rename("measured")
        )
        bins = (
            data.groupby(["group", "category", "bin"])
            .weight.sum()
            .reset_index()
            .merge(valid, on=["group", "category"])
        )
        bins["denominator"] = bins.group.map(den)
        save("atlas" + str(number), bins, PUBLIC, source)
    for key, num in [("ASTRO", 2), ("GBM", 3)]:
        base = f"Data{num}/survival/"
        project(
            key + "_km",
            base + key + "_primary_data.tsv",
            "group os_time os_event",
            tier=PRIVATE,
        )
        project(
            key + "_model",
            base + key + "_primary_model_data.tsv",
            "group os_time os_event sex age10 purity10 PC1_z PC2_z"
            + (" grade" if num == 2 else ""),
            tier=PRIVATE,
        )
        for table, columns in [
            ("all_KM_tests", "n events p_value"),
            ("all_cox_terms", "term estimate p.value conf.low conf.high"),
        ]:
            project(
                key + "_" + table,
                base + table + ".tsv",
                columns,
                f"analysis=='{key}_primary'",
            )
    project(
        "astro_order",
        "Data2/ordering/Figure_2g_event_ordering.tsv",
        "group display ordered_events event_ids realizations_in_order total_realizations percentage",
    )
    project(
        "gbm_order",
        "Data3/ordering/figure_4d_7p_ordering.tsv",
        "group event event_id gain_event_id before total percentage",
    )
    features = "Data2/features/"
    project(
        "dosage",
        features + "tp53_copy_number_analysis_data.tsv",
        "Evo_Group total_cn_raw mutant_copies_raw total_cn_display mutant_copies_display",
        tier=PRIVATE,
    )
    project(
        "dosage_fit", features + "tp53_copy_number_model_terms.tsv", "term estimate"
    )
    order = read(features + "astro_focused_sample_order.tsv")[
        ["Tumor_Barcode", "Evo_Group"]
    ].reset_index(names="position")
    records = []
    for label in ["mutation", "promoter", "allele_specific_cn"]:
        table = read(features + "astro_focused_data_" + label + ".tsv").merge(
            order, on="Tumor_Barcode", validate="many_to_one"
        )
        table["track"] = table.Gene + (" CN" if label == "allele_specific_cn" else "")
        records.append(table[["position", "Evo_Group", "track", "Alteration"]])
    # The legacy CN matrix omitted one group's regional CIC calls. Reconcile
    # both groups against the same archived GRCh38 interval before drawing 3a,c.
    genes = read("Data1/ordering/keys/PL_gene_coordinates_hg38.tsv")
    (cic,) = list(genes.loc[genes.symbol.eq("CIC")].itertuples())
    records[-1] = records[-1][records[-1].track.ne("CIC CN")]
    for suffix in ("a", "b"):
        segments = read(f"Data1/ordering/keys/M2_{suffix}_mergedseg_G1.txt")
        matches = segments[
            (segments.chr.astype(str) == str(cic.seqnames))
            & (segments.startpos <= cic.end)
            & (segments.endpos >= cic.start)
            & segments.CNA.isin(["dGain", "dLOH"])
        ]
        calls = (
            matches.groupby("Tumour_Name")
            .CNA.agg(set)
            .map(
                lambda v: (
                    "Amplified LOH"
                    if len(v) == 2
                    else ("Gain" if "dGain" in v else "LOH")
                )
            )
        )
        mapped = order.merge(
            calls.rename("Alteration"), left_on="Tumor_Barcode", right_index=True
        )
        records.append(
            mapped.assign(track="CIC CN")[
                ["position", "Evo_Group", "track", "Alteration"]
            ]
        )
    save(
        "onco",
        pd.concat(records),
        PRIVATE,
        features
        + "astro_focused_data_{mutation,promoter,allele_specific_cn}.tsv + astro_focused_sample_order.tsv + Data1/ordering/keys/{M2_a,M2_b}_mergedseg_G1.txt + PL_gene_coordinates_hg38.tsv",
    )
    project(
        "tp53",
        features + "Figure_3i_TP53_prevalence.tsv",
        "event group count denominator",
        "shown_in_Fig_3i == True",
    )
    tests = read(features + "tests_29.tsv")
    effects = read(features + "tests_12.tsv")
    vars = list(dict.fromkeys([*tests.variable, *effects.variable]))
    project(
        "astro_values",
        features + "figure3_sample_metrics.tsv",
        "Evo_Group " + " ".join(vars),
        tier=PRIVATE,
    )
    project(
        "tests29",
        features + "tests_29.tsv",
        "variable test_family n_group1 n_group2 value_group1 value_group2 pvalue q_BH_29",
    )
    project(
        "effects",
        features + "tests_12.tsv",
        "variable metric value_transform standardized_mean_difference pvalue adjusted_pvalue",
    )
    project(
        "astro_de",
        "Data2/RNA/ASTRO_plate_adjusted_DESeq2.tsv",
        "Symbol log2FoldChange padj",
    )
    project(
        "astro_hallmark",
        features + "ASTRO_Hallmark_enrichment.tsv",
        "pathway NES BH_q_across_50_Hallmark_sets",
        "shown_in_Fig_3k == True",
    )
    project(
        "gain_time",
        "Data1/features/patient_gain_times.tsv",
        "Group Mean_time",
        "Analysis=='all_chromosomes' and Mean_time==Mean_time",
        PRIVATE,
    )
    project(
        "gain_q",
        "Data1/features/gain_timing_group_comparisons.tsv",
        "A B N_A N_B Difference CI_low CI_high P_permutation BH_q_main_family",
        "Analysis=='all_chromosomes'",
    )
    project(
        "math",
        "Data3/heterogeneity/math_eligibility.tsv",
        "group math_score BB_Purity PGA log2_depth",
        "primary and complete",
        PRIVATE,
    )
    project(
        "math_q",
        "Data3/heterogeneity/math_group_contrasts.tsv",
        "contrast estimate q_BH",
        "model=='adjusted'",
    )
    for key, prefix in [("CNA", "allele_specific_CNA"), ("Subclonal", "subclonal_SNV")]:
        project(
            key,
            "Data3/features/" + prefix + "_model_data.tsv",
            "Denovo_Group Response Age10 Male Purity LogDepth LogNormalDepth",
            tier=PRIVATE,
        )
    project(
        "burden_q",
        "Data3/features/burden_adjusted_comparisons.tsv",
        "Metric A B N_A N_B Estimate SE_HC3 BH_q",
        "Family=='GBM_groups' and Variant=='primary' and Metric in ['Subclonal','CNA']",
    )
    project(
        "burden_family",
        "Data3/features/burden_adjusted_comparisons.tsv",
        "Family Metric A B P BH_q",
        "Variant=='primary'",
    )
    project(
        "gbm_values",
        "Data3/heterogeneity/figure4_six_metric_values.tsv",
        "DN_Group metric value",
        "metric in ['PGA','Ploidy']",
        PRIVATE,
    )
    project(
        "gbm_q",
        "Data3/heterogeneity/figure4_six_metric_pairwise_tests.tsv",
        "metric group1 group2 q_value",
        "metric in ['PGA','Ploidy']",
    )
    ec = "Data3/primary_ecDNA/"
    project(
        "amplicons",
        ec + "panel_a_amplicon_tumor_counts.tsv",
        "DN_Group amplicon_class n_amplicons",
        tier=PRIVATE,
    )
    project(
        "amplicon_rates",
        ec + "panel_a_amplicon_rates.tsv",
        "DN_Group amplicon_class positive total n_features",
    )
    project(
        "oncogene_count",
        ec + "panel_b_ecdna_oncogene_burden.tsv",
        "DN_Group n_distinct_oncogenes",
        tier=PRIVATE,
    )
    roster = read(ec + "panel_b_ecdna_oncogene_burden.tsv")[
        ["Tumor_Barcode", "DN_Group"]
    ].reset_index(names="tumor")
    calls = read(ec + "panel_bc_tumor_gene_calls.tsv").merge(
        roster, on="Tumor_Barcode", validate="many_to_one"
    )
    save(
        "ecdna_calls",
        calls[["tumor", "DN_Group", "gene"]],
        PRIVATE,
        ec + "panel_bc_tumor_gene_calls.tsv + panel_b_ecdna_oncogene_burden.tsv",
    )
    project(
        "genes",
        ec + "panel_c_oncogene_prevalence.tsv",
        "gene DN_Group positive denominator pct",
    )
    project(
        "gene_tests",
        ec + "panel_c_oncogene_one_vs_rest_fisher.tsv",
        "gene DN_Group odds_ratio p_value fdr",
    )
    project(
        "pairs",
        ec + "panel_c_pair_prevalence.tsv",
        "gene_1 gene_2 DN_Group positive denominator pct",
        "in_figure == True",
    )
    project(
        "egfr_cn",
        ec + "panel_d_egfr_ecdna_copy_number.tsv",
        "DN_Group max_egfr_ecDNA_cn",
        tier=PRIVATE,
    )
    project(
        "egfr_rna",
        ec + "panel_e_egfr_expression.tsv",
        "DN_Group EGFR_expression",
        tier=PRIVATE,
    )
    project(
        "egfr_q",
        ec + "panel_e_pairwise_tests.tsv",
        "metric group_1 group_2 fdr",
        "metric in ['EGFR expression','EGFR ecDNA maximum copy number']",
    )
    project(
        "fusion",
        ec + "panel_f_egfr_fusion_classes.tsv",
        "DN_Group Architecture n_tumors total_tumors",
    )
    project("hallmark", "Data3/RNA/Hallmark_display.tsv", "pathway contrast NES FDR")
    project(
        "rna_state",
        "Data3/RNA/GBM_state_analysis_metadata.tsv",
        "DN_Group dominant_state RNA_Center BB_Purity",
        tier=PRIVATE,
    )
    project(
        "state_p",
        "Data3/RNA/GBM_state_global.tsv",
        "N P",
        "Model=='joint' and Purity_Source=='BB_Purity' and Outcome=='Dominant state'",
    )
    archive = packages["Data3"]
    sel = json.loads(archive.read(ec + "analysis_selection.json"))
    save(
        "selected_genes",
        pd.DataFrame({"gene": sel["genes"]}),
        PUBLIC,
        ec + "analysis_selection.json",
    )
    pd.DataFrame(manifest).to_csv(ROOT / "data/manifest.tsv", sep="\t", index=False)
    for archive in packages.values():
        archive.close()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archives", type=Path)
    parser.add_argument(
        "--editorial-dir",
        type=Path,
        help="Directory holding the 103 separate publication PDFs.",
    )
    args = parser.parse_args()
    export(args.archives)
    if args.editorial_dir:
        destination = ROOT / "data/external/editorial"
        components = json.loads(
            (ROOT / "functions/styles/editorial_layout.json").read_text()
        )["objects"]
        for item in components:
            source = args.editorial_dir / item["file"]
            if hashlib.sha256(source.read_bytes()).hexdigest() != item["sha256"]:
                raise ValueError(f"Unexpected publication component: {source.name}")
        destination.mkdir(parents=True, exist_ok=True)
        for item in components:
            shutil.copyfile(
                args.editorial_dir / item["file"], destination / item["file"]
            )
