"""Figure 5. Primary-tumor metrics, filter-passing ecDNA and matched RNA cohorts."""

import numpy as np
from matplotlib.patches import Patch, Rectangle
from figure_style import GBM, COLORS, ALIAS, box
from ordering_clinical import chronology


def aliases(x):
    return ALIAS.get(x, x)


def qs(data, cols):
    return [
        (aliases(a), aliases(b), float(v))
        for a, b, v in data[list(cols)].itertuples(index=False, name=None)
    ]


def metric(s, letter, data, gcol, vcol, label, comparisons, scale=1.0, log=False):
    groups = data[gcol].replace(ALIAS)
    ax = s.axis(letter, (0.27, 0.12, 0.69, 0.69))
    box(
        ax,
        GBM,
        [scale * data.loc[groups == g, vcol] for g in GBM],
        label,
        comparisons,
        log,
    )


def fig5(s):
    d = s.data
    metric(
        s,
        "a",
        d["gain_time"],
        "Group",
        "Mean_time",
        "Gain molecular time",
        qs(s.derived["gain_tests"], ("A", "B", "q")),
    )
    chronology(s, "b", "GBM", "Latency")
    math_q = [
        (*row.contrast.split(" minus "), row.q)
        for row in s.derived["math_tests"].itertuples()
    ]
    metric(s, "c", d["math"], "group", "math_score", "MATH score", math_q)
    for letter, key, label in [
        ("d", "Subclonal", "Subclonal SNVs (%)"),
        ("f", "CNA", "Allele-specific CNA (%)"),
    ]:
        metric(
            s,
            letter,
            d[key],
            "Denovo_Group",
            "Response",
            label,
            qs(s.derived["burden_tests"].query("Metric==@key"), ("A", "B", "q")),
            100,
        )
    for letter, key, label in [
        ("e", "PGA", "Genome altered (%)"),
        ("g", "Ploidy", "Ploidy"),
    ]:
        metric(
            s,
            letter,
            d["gbm_values"].query("metric==@key"),
            "DN_Group",
            "value",
            label,
            qs(
                s.derived["genome_tests"].query("metric==@key"),
                ("group1", "group2", "q"),
            ),
        )
    ax = s.axis("h", (0.25, 0.105, 0.61, 0.75))
    types = ["Linear", "ecDNA", "BFB", "Complex-non-cyclic", "FAN"]
    counts = d["amplicons"]
    shades = ["#d7c6e2", "#af8cbe", "#80598f", "#502755"]
    ticks = []
    labels = []
    for i, g in enumerate(GBM):
        sub = counts.loc[counts.DN_Group.map(ALIAS) == g]
        n = int((sub.amplicon_class == types[0]).sum())
        ax.text(0, i * 6.6 - 0.9, f"{g} (n = {n})", fontsize=4.6)
        for j, t in enumerate(types):
            y = i * 6.6 + j
            positives = sub.loc[
                (sub.amplicon_class == t) & (sub.n_amplicons > 0), "n_amplicons"
            ].sort_values()
            for k, v in enumerate(positives):
                ax.add_patch(
                    Rectangle(
                        (100 * k / n, y - 0.35),
                        100 / n,
                        0.7,
                        facecolor=shades[min(int(v), 4) - 1],
                        lw=0,
                    )
                )
            ticks.append(y)
            labels.append(t.replace("Complex-non-cyclic", "Complex non-cyclic"))
    ax.set_yticks(ticks, labels, fontsize=4.1)
    ax.set(
        xlim=(0, 75),
        ylim=(18.4, -1.8),
        xlabel="Tumors (%)",
        title="Amplicon architecture",
    )
    ax.legend(
        handles=[Patch(facecolor=c, label=str(i + 1)) for i, c in enumerate(shades)],
        title="Features\nper tumor",
        title_fontsize=4.4,
        fontsize=4.4,
        loc="upper left",
        bbox_to_anchor=(0.90, 1),
    )
    genes = d["selected_genes"].gene.tolist()
    prev = d["genes"].pivot(index="gene", columns="DN_Group", values="pct").loc[genes]
    ax = s.axis("i", (0.12, 0.21, 0.34, 0.62))
    ax.imshow(prev, cmap="BuPu", aspect="auto", vmin=0, vmax=100)
    tests = s.derived["ecdna_tests"].set_index(["gene", "DN_Group"])
    for y, gene in enumerate(genes):
        for x, group in enumerate(prev.columns):
            ax.text(
                x,
                y,
                f"{prev.loc[gene, group]:.0f}%",
                ha="center",
                va="center",
                fontsize=4.6,
            )
            if (gene, group) in tests.index:
                r = tests.loc[(gene, group)]
                if r.q < 0.05:
                    ax.plot(
                        x + 0.39,
                        y,
                        "^" if r.odds_ratio > 1 else "v",
                        color="#71334e",
                        ms=2.3,
                    )
    ax.set_yticks(range(len(genes)), genes, fontsize=4.9)
    den = d["genes"].groupby("DN_Group").denominator.first().tolist()
    ax.set_xticks(range(3), [f"{g}\nn = {n}" for g, n in zip(GBM, den)], fontsize=4.2)
    ax.xaxis.tick_top()
    ax.tick_params(length=0)
    ax.set_xlabel("Tumors with each gene (%)", fontsize=4.6)
    ax = s.axis("i", (0.63, 0.21, 0.34, 0.62))
    partners = {
        "EGFR": "MDM4",
        "AGAP2": "EGFR",
        "CDK4": "AGAP2",
        "MDM2": "AGAP2",
        "PDGFRA": "CHIC2",
        "CNTN2": "MDM4",
    }
    for y, gene in enumerate(genes):
        if gene not in partners:
            continue
        a, b = sorted((gene, partners[gene]))
        pair = d["pairs"].query("gene_1==@a and gene_2==@b").sort_values("DN_Group")
        for j, r in enumerate(pair.itertuples()):
            ax.plot(
                r.pct,
                y + (j - 1) * 0.20,
                ["o", "s", "D"][j],
                ms=2.5,
                color=COLORS[GBM[j]],
            )
    ax.set_yticks(
        range(len(genes)),
        ["with " + partners[g] if g in partners else "" for g in genes],
        fontsize=4.3,
    )
    ax.set(xlim=(0, 40), ylim=(len(genes) - 0.5, -0.5), xticks=[0, 10, 20, 30, 40])
    ax.set_xlabel("Tumors carrying both (%)", fontsize=4.5)
    s.legend(
        ax,
        GBM,
        ncol=3,
        loc="lower right",
        bbox_to_anchor=(1, 1),
        fontsize=4.1,
        columnspacing=0.5,
    )
    x, y, w, h = s.frames["i"][0]
    s.text(
        x + w * 0.5,
        y + 6,
        "ecDNA oncogene prevalence and co-carriage",
        size=6.1,
        ha="center",
    )
    ax = s.axis("j", (0.29, 0.20, 0.68, 0.61))
    # R's Gaussian density estimator, bandwidth 0.60, from 0 through 11.
    ridges = s.derived["ridges"]
    for i, g in enumerate(GBM):
        r = ridges[ridges.DN_Group.map(ALIAS) == g]
        ax.fill_between(r.x, 2 - i, 2 - i + r.height, color=COLORS[g], alpha=0.84)
    ax.set_yticks([2, 1, 0], [f"{g}\nn = {n}" for g, n in zip(GBM, den)], fontsize=4.7)
    ax.set(xlim=(0, 11), xlabel="Distinct oncogenes", title="Oncogene burden")
    for letter, key, val, metric_name, label in [
        (
            "k",
            "egfr_cn",
            "max_egfr_ecDNA_cn",
            "EGFR ecDNA maximum copy number",
            "Max. EGFR ecDNA copies",
        ),
        (
            "l",
            "egfr_rna",
            "EGFR_expression",
            "EGFR expression",
            "EGFR expression (VST)",
        ),
    ]:
        metric(
            s,
            letter,
            d[key],
            "DN_Group",
            val,
            label,
            qs(
                s.derived["egfr_tests"].query("metric==@metric_name"),
                ("group_1", "group_2", "q"),
            ),
            log=letter == "k",
        )
    ax = s.axis("m", (0.20, 0.17, 0.73, 0.63))
    fusion = d["fusion"].pivot(
        index="DN_Group", columns="Architecture", values="n_tumors"
    )
    fusion_n = fusion.sum(axis=1)
    fusion = fusion.div(fusion_n, axis=0) * 100
    bottom = np.zeros(3)
    for key, color in zip(
        ["All others", "EGFRvIII", "None"], ["#00a78e", "#6cabb5", "#cccccc"]
    ):
        v = fusion[key].to_numpy()
        ax.bar(range(3), v, bottom=bottom, color=color, label=key, width=0.66)
        for j, p in enumerate(v):
            ax.text(
                j, bottom[j] + p / 2, f"{p:.0f}%", ha="center", va="center", size=4.8
            )
        bottom += v
    ax.set(ylim=(0, 100), ylabel="EGFR fusion class (%)")
    ax.set_xticks(
        range(3), [f"{g}\nn = {n}" for g, n in zip(GBM, fusion_n)], fontsize=4.8
    )
    ax.legend(
        loc="lower center",
        bbox_to_anchor=(0.5, 1),
        ncol=3,
        fontsize=4.1,
        columnspacing=0.6,
    )
    pathways = d["hallmark"]
    names = pathways.pathway.unique().tolist()
    for j, contrast in enumerate(["DN2_vs_DN1", "DN3_vs_DN1", "DN3_vs_DN2"]):
        ax = s.axis("n", (0.35 + 0.205 * j, 0.21, 0.184, 0.60))
        sub = pathways.query("contrast==@contrast")
        low, high = {"DN2_vs_DN1": (0, 1), "DN3_vs_DN1": (0, 2), "DN3_vs_DN2": (1, 2)}[
            contrast
        ]
        ax.scatter(
            sub.NES,
            [names.index(k) for k in sub.pathway],
            s=2 + np.minimum(-np.log10(sub.FDR), 30) * 0.57,
            c=[COLORS[GBM[high if v > 0 else low]] for v in sub.NES],
        )
        ax.axvline(0, ls=":", lw=0.4, color=".5")
        ax.set(ylim=(len(names) - 0.5, -0.5), xlim=(-3.6, 3.6), xticks=[-3, 0, 3])
        ax.set_yticks(
            range(len(names)),
            [n.replace("_", " ").capitalize() for n in names] if j == 0 else [],
            fontsize=4.6,
        )
        ax.set_title(f"{GBM[low]} − | + {GBM[high]}", fontsize=4.5)
        if j == 1:
            ax.set_xlabel("Normalized enrichment score", fontsize=5.2)
    ax = s.axis("o", (0.24, 0.21, 0.72, 0.58))
    states = d["rna_state"]
    tab = states.groupby(["DN_Group", "dominant_state"]).size().unstack()
    totals = tab.sum(axis=1)
    left = np.zeros(3)
    for state, color in zip(
        ["AC-like", "NPC-like", "OPC-like", "MES-like"],
        ["#5a9bc6", "#8274a9", "#98b49c", "#daa326"],
    ):
        v = (tab[state] / totals * 100).to_numpy()
        ax.barh(range(3), v, left=left, color=color, label=state, height=0.6)
        for j, p in enumerate(v):
            ax.text(left[j] + p / 2, j, f"{p:.0f}%", ha="center", va="center", size=4.7)
        left += v
    ax.set_yticks(range(3), [f"{g} (n = {n})" for g, n in zip(GBM, totals)], fontsize=5)
    ax.invert_yaxis()
    ax.set(
        xlim=(0, 100),
        xlabel="Tumors by dominant RNA state (%)",
        title=f"Adjusted P = {s.derived['state_test'].p.item():.1e}",
    )
    ax.legend(
        ncol=4,
        loc="lower center",
        bbox_to_anchor=(0.5, -0.57),
        fontsize=4.4,
        columnspacing=0.55,
    )
