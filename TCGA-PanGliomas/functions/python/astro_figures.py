"""Figures 1–4 drawn from the December analysis tables."""

from matplotlib.patches import Rectangle, Patch
import numpy as np
import pandas as pd
from figure_style import ASTRO, GBM, SUB, COLORS, ALIAS, box, qlabel
from ordering_clinical import orders, atlas, clinical, chronology


def fig1(s):
    orders(
        s,
        ["M1_" + k for k in "abcd"],
        [
            "Pan-glioma ordering",
            "Group 1 (GBM-enriched)",
            "Group 2 (ASTRO-enriched)",
            "Group 3 (OLIGO-enriched)",
        ],
    )
    atlas(s, "b", SUB)
    for letter, metric in zip("cde", ["MRCA_age", "Diagnosis", "Latency"]):
        chronology(s, letter, "Subtypes", metric)
    ax = s.axis("f", (0.29, 0.16, 0.68, 0.63))
    for i, g in enumerate(SUB):
        for j, cat in enumerate(["C>T at CpG", "T>C"]):
            r = s.data["spectra"].query("group==@g and category==@cat").iloc[0]
            ax.errorbar(
                r.mean_delta_pp,
                i + (j - 0.5) * 0.27,
                xerr=[
                    [r.mean_delta_pp - r.ci_lower_pp],
                    [r.ci_upper_pp - r.mean_delta_pp],
                ],
                fmt="o",
                color=COLORS[g],
                mfc="white" if j else COLORS[g],
                lw=0.65,
                ms=2.9,
            )
    ax.set_yticks(
        range(3),
        [f"{g}\nn = {s.data['spectra'].query('group==@g').n.iloc[0]}" for g in SUB],
        fontsize=4.8,
    )
    ax.invert_yaxis()
    ax.axvline(0, ls=":", lw=0.4, color=".4")
    ax.set_xlabel("Subclonal − clonal (pp)", fontsize=4.7)
    ax.set_title("Substitution shares\nFilled: CpG C>T    Open: T>C", fontsize=5.6)
    ax = s.axis("g", (0.20, 0.17, 0.75, 0.63))
    for group in SUB:
        b = (
            s.data["bic"]
            .query("subtype==@group")
            .groupby("G")
            .delta_vs_selected.quantile([0.25, 0.5, 0.75])
            .unstack()
        )
        ax.plot(b.index, b[0.5], color=COLORS[group], lw=0.85, label=group)
        ax.fill_between(b.index, b[0.25], b[0.75], color=COLORS[group], alpha=0.22)
        k = {"ASTRO": 2, "OLIGO": 1, "GBM": 3}[group]
        ax.plot(k, b.loc[k, 0.5], marker="o", mfc="white", mec=COLORS[group], ms=3)
    ax.set(xticks=range(1, 7), xlabel="Mixture components (G)", ylabel="Paired ΔBIC")
    ax.set_title("Within-subtype model selection")
    ax.legend(fontsize=4.1, loc="upper left")


def event_comparisons(s, letter, astro):
    groups = ASTRO if astro else GBM
    tab = s.derived["astro_order" if astro else "gbm_order"].copy()
    if astro:
        tab = tab.query("display=='pairwise plot'")
    field = "ordered_events" if astro else "event"
    names = tab[field].drop_duplicates().tolist()
    ax = s.axis(letter, (0.36 if astro else 0.13, 0.17, 0.60 if astro else 0.82, 0.66))
    for i, g in enumerate(groups):
        d = tab.loc[tab.group == g].set_index(field)
        for j, label in enumerate(names):
            r = d.loc[label]
            y = j + 0.13 * (i - (len(groups) - 1) / 2)
            ax.plot(r.percentage, y, "o", color=COLORS[g], ms=2.4)
    ax.set(
        xlim=(-3, 103), xticks=[0, 25, 50, 75, 100], xlabel="Realizations in order (%)"
    )
    ax.set_yticks(
        range(len(names)), [v.replace(" -> ", " before ") for v in names], fontsize=4.9
    )
    ax.invert_yaxis()
    ax.xaxis.grid(True, lw=0.35, color=".82")
    s.legend(
        ax,
        groups,
        loc="lower center",
        bbox_to_anchor=(0.5, 1),
        ncol=len(groups),
        fontsize=4.7,
    )
    # Put percentages in an adjacent table when three groups overlap (Fig. 4d).
    if not astro:
        ax.set_position(
            [
                ax.get_position().x0,
                ax.get_position().y0,
                ax.get_position().width * 0.54,
                ax.get_position().height,
            ]
        )
        for i, g in enumerate(groups):
            for j, label in enumerate(names):
                value = tab.loc[
                    (tab.group == g) & (tab[field] == label), "percentage"
                ].item()
                ax.text(
                    1.18 + 0.28 * i,
                    j,
                    f"{value:g}%",
                    transform=ax.get_yaxis_transform(),
                    ha="center",
                    fontsize=4.65,
                    color=COLORS[g],
                )
    else:
        for r in tab.itertuples():
            ax.annotate(
                f"{r.percentage:g}%",
                (r.percentage, names.index(r.ordered_events)),
                xytext=(0, 3 if r.group == ASTRO[0] else -6),
                textcoords="offset points",
                ha="center",
                fontsize=4.1,
                color=COLORS[r.group],
            )


def fig2(s):
    orders(s, ["M2_a", "M2_b"], ASTRO)
    clinical(s, "ASTRO")
    atlas(s, "d", ASTRO)
    chronology(s, "e", "ASTRO", "MRCA_age")
    chronology(s, "f", "ASTRO", "Diagnosis")
    event_comparisons(s, "g", True)
    ax = s.axis("h", (0.21, 0.14, 0.74, 0.66))
    vals = s.data["dosage"]
    coeff = s.derived["tp53_fit"].estimate.to_numpy()
    for i, g in enumerate(ASTRO):
        data = vals[vals.Evo_Group.map(ALIAS) == g]
        rng = np.random.default_rng(41 + i)
        ax.scatter(
            data.total_cn_display + rng.uniform(-0.09, 0.09, len(data)),
            data.mutant_copies_display + rng.uniform(-0.09, 0.09, len(data)),
            s=1.15,
            alpha=0.53,
            color=COLORS[g],
            label=f"{g} (n = {len(data)})",
        )
        x = np.arange(1, 6)
        ax.plot(
            x,
            coeff[0] + coeff[1] * (x - 2) + i * (coeff[2] + coeff[3] * (x - 2)),
            color=COLORS[g],
            lw=0.8,
        )
    ax.plot([0, 5], [0, 5], ls="--", lw=0.55, color=".5")
    ax.set(
        xlabel="Total TP53 copies",
        ylabel="Mutant TP53 copies",
        xlim=(0.5, 5.4),
        ylim=(0, 5.6),
    )
    ax.set_xticks(range(1, 6), ["1", "2", "3", "4", "≥5"])
    ax.legend(fontsize=4.3)


def grouped_bars(ax, counts, labels, xlabel):
    centers = np.arange(len(labels))
    for idx, g in enumerate(ASTRO):
        sub = counts.loc[counts.group == g].set_index("event").reindex(labels)
        values = 100 * sub["count"] / sub.denominator
        ys = centers + (idx - 0.5) * 0.31
        ax.barh(ys, values, height=0.28, color=COLORS[g], label=g)
        for y, p, n in zip(ys, values, sub["count"]):
            ax.text(p + 0.9, y, f"{p:.1f}% ({int(n)})", fontsize=4.7, va="center")
    ax.set_yticks(centers, labels)
    ax.invert_yaxis()
    ax.set_xlabel(xlabel)
    ax.set_xlim(0, 130 if xlabel.startswith("TP53") else 65)
    ax.legend(ncol=2, fontsize=4.5, loc="lower center", bbox_to_anchor=(0.5, 1))


def fig3(s):
    calls = s.data["onco"].copy()
    calls["group"] = calls.Evo_Group.replace(ALIAS)
    tracks = ["TP53", "ATRX", "CIC", "TERT", "TP53 CN", "CIC CN"]
    palette = {
        "Missense_Mutation": "#448C44",
        "Frame_Shift_Del": "#638BAF",
        "Frame_Shift_Ins": "#936AB3",
        "Nonsense_Mutation": "#B53236",
        "In_Frame_Del": "#955F34",
        "Splice_Site": "#F2A237",
        "Promoter": "#829341",
        "LOH": "#477768",
        "Gain": "#DDB249",
        "Amplified LOH": "#208B79",
    }
    ax = s.axis("a", (0.18, 0.19, 0.81, 0.51))
    for j, track in enumerate(tracks):
        ax.add_patch(Rectangle((-0.5, j - 0.5), 263, 1, color="#ececec", lw=0))
        for pos, d in calls[calls.track == track].groupby("position"):
            for k, v in enumerate(d.Alteration):
                ax.add_patch(
                    Rectangle(
                        (pos - 0.45, j - 0.45 + 0.9 * k / len(d)),
                        0.9,
                        0.9 / len(d),
                        color=palette[v],
                        lw=0,
                    )
                )
    ax.axvline(171.5, color="black", lw=0.5)
    ax.set(xlim=(-0.5, 262.5), ylim=(5.5, -0.55), xticks=[])
    ax.set_yticks(range(6), tracks)
    ax.tick_params(length=0, labelsize=4.8)
    ax.set_title(
        "Mutation and copy-number landscape\nASTRO-1 (n = 172)                         ASTRO-2 (n = 91)",
        fontsize=5.6,
    )
    ax.legend(
        handles=[
            Patch(facecolor=c, label=k.replace("_Mutation", "").replace("_", " "))
            for k, c in palette.items()
        ],
        ncol=5,
        loc="upper center",
        bbox_to_anchor=(0.48, -0.03),
        fontsize=4.1,
        columnspacing=0.6,
        handlelength=0.7,
    )
    grouped_bars(
        s.axis("b", (0.22, 0.20, 0.72, 0.64)),
        s.data["tp53"],
        ["Mutation", "Gain only", "Gain + LOH"],
        "TP53 event prevalence (%)",
    )
    rows = []
    for g, n in zip(ASTRO, [172, 91]):
        z = calls.query("group==@g")
        for event, mask in [
            ("Mutation", z.track == "CIC"),
            (
                "Regional LOH",
                (z.track == "CIC CN") & z.Alteration.isin(["LOH", "Amplified LOH"]),
            ),
            (
                "Regional gain",
                (z.track == "CIC CN") & z.Alteration.isin(["Gain", "Amplified LOH"]),
            ),
        ]:
            rows.append(
                dict(
                    group=g,
                    event=event,
                    count=z.loc[mask, "position"].nunique(),
                    denominator=n,
                )
            )
    grouped_bars(
        s.axis("c", (0.25, 0.20, 0.70, 0.65)),
        pd.DataFrame(rows),
        ["Mutation", "Regional LOH", "Regional gain"],
        "CIC event prevalence (%)",
    )
    tests = s.derived["astro_tests"].set_index("variable")
    for letter, variables in [
        ("d", ["TERT_promoter_hotspot"]),
        ("h", ["any_hc_ct", "multi_hc_ct"]),
    ]:
        ax = s.axis(letter, (0.22, 0.17, 0.74, 0.64))
        center = np.arange(len(variables))
        for idx, g in enumerate(ASTRO):
            dat = tests.loc[variables]
            ns = dat["n_group" + str(idx + 1)]
            counts = dat["value_group" + str(idx + 1)]
            percent = 100 * counts / ns
            xs = center + (idx - 0.5) * 0.38
            ax.bar(xs, percent, 0.35, color=COLORS[g], label=g)
            for x, p, k, n in zip(xs, percent, counts, ns):
                ax.text(
                    x,
                    p + 0.6,
                    f"{p:.1f}%" + (f"\n({int(k)}/{int(n)})" if letter == "d" else ""),
                    ha="center",
                    fontsize=4.6,
                )
        ax.set_ylim(
            0,
            max(
                (100 * dat.value_group1 / dat.n_group1).max(),
                (100 * dat.value_group2 / dat.n_group2).max(),
            )
            * 1.5,
        )
        for x, key in enumerate(variables):
            ax.text(
                x,
                0.95,
                qlabel(tests.loc[key, "q"]),
                ha="center",
                transform=ax.get_xaxis_transform(),
                fontsize=4.8,
            )
        ax.set_xticks(
            center,
            ["TERT promoter"] if letter == "d" else ["Any HC CT", "Multi-chr CT"],
        )
        ax.set_ylabel("Tumors (%)")
        ax.legend(fontsize=4.3, ncol=2, loc="lower center", bbox_to_anchor=(0.48, 1))
    vals = s.data["astro_values"]
    for letter, var, label, trans in [
        ("e", "TERT_expr", "TERT expression (VST)", lambda x: x),
        ("f", "TL_Ratio", "Telomere length, log2(T/N)", lambda x: x),
        (
            "g",
            "high_quality_sv_count",
            "log10(SV count + 1)",
            lambda x: np.log10(x + 1),
        ),
    ]:
        box(
            s.axis(letter, (0.28, 0.14, 0.68, 0.68)),
            ASTRO,
            [trans(vals.loc[vals.Evo_Group.map(ALIAS) == g, var]) for g in ASTRO],
            label,
            [(ASTRO[0], ASTRO[1], tests.loc[var, "q"])],
        )
    ax = s.axis("i", (0.49, 0.14, 0.36, 0.74))
    d = s.derived["astro_effects"]
    ax.barh(
        range(len(d)),
        d.effect,
        color=[COLORS[ASTRO[int(v < 0)]] for v in d.effect],
        height=0.63,
    )
    ax.set_yticks(range(len(d)), d.metric, fontsize=4.5)
    ax.invert_yaxis()
    ax.axvline(0, color=".3", lw=0.4)
    ax.set_xlabel("Standardized mean difference")
    ax.set_title("Genomic feature differences")
    for j, v in enumerate(d.q):
        ax.text(
            1.03,
            j,
            f"{v:.3f}",
            transform=ax.get_yaxis_transform(),
            va="center",
            size=4.6,
        )
    ax.text(1.03, 1.02, "BH q", transform=ax.transAxes, fontsize=4.7)
    ax = s.axis("j", (0.14, 0.17, 0.82, 0.66))
    de = s.data["astro_de"].dropna(subset=["padj", "log2FoldChange"]).copy()
    de["pheight"] = -np.log10(de.padj.clip(lower=1e-300))
    ax.scatter(
        de.log2FoldChange,
        de.pheight,
        s=0.43,
        linewidths=0,
        c=np.where(
            de.padj >= 0.05,
            "#bdbdbd",
            np.where(de.log2FoldChange > 0, COLORS[ASTRO[1]], COLORS[ASTRO[0]]),
        ),
    )
    for r in de.loc[de.Symbol.isin(["ETV4", "CREB3L1", "EDA2R"])].itertuples():
        ax.annotate(
            r.Symbol,
            (r.log2FoldChange, r.pheight),
            xytext=(2, 2),
            textcoords="offset points",
            fontsize=4.7,
        )
    ax.axhline(-np.log10(0.05), lw=0.45, ls="--", color=".5")
    ax.set(
        xlabel="Expression log2 FC (ASTRO-2 vs ASTRO-1)",
        ylabel="−log10(FDR)",
        title="Differentially expressed genes",
    )
    ax = s.axis("k", (0.42, 0.16, 0.44, 0.70))
    hl = s.data["astro_hallmark"]
    ax.scatter(
        hl.NES, range(len(hl)), c=[COLORS[ASTRO[int(v > 0)]] for v in hl.NES], s=10
    )
    ax.set_yticks(
        range(len(hl)),
        [v.replace("HALLMARK_", "").replace("_", " ").capitalize() for v in hl.pathway],
        fontsize=4.9,
    )
    ax.invert_yaxis()
    ax.axvline(0, color=".5", ls=":", lw=0.45)
    ax.set(xlabel="Normalized enrichment score", title="Hallmark pathway enrichment")
    for j, v in enumerate(hl.BH_q_across_50_Hallmark_sets):
        ax.text(
            1.05,
            j,
            f"{v:.2g}",
            transform=ax.get_yaxis_transform(),
            size=4.7,
            va="center",
        )
    ax.text(1.05, 1.02, "BH q", transform=ax.transAxes, fontsize=4.7)


def fig4(s):
    orders(s, ["M4_a", "M4_b", "M4_c"], GBM)
    clinical(s, "GBM")
    event_comparisons(s, "d", False)
    atlas(s, "e", GBM)
