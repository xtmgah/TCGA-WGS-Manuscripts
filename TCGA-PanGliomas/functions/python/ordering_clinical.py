"""Plackett–Luce displays, molecular timing atlases, chronology and survival."""

from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Wedge
import numpy as np
from figure_style import ALIAS, ASTRO, GBM, SUB, COLORS, EVENT, box


def legend_swatch(sheet, x, y, color):
    from matplotlib.patches import Rectangle

    return Rectangle(
        (x / 510, 1 - (y + 2) / 510),
        3 / 510,
        4 / 510,
        transform=sheet.figure.transFigure,
        color=color,
        lw=0,
    )


def orders(s, keys, headings):
    s.text(
        34, 28, "Mutation     Gain     Loss     Homozygous deletion     WGD", size=5.2
    )
    for x, c in zip([30, 58, 75, 93, 154], EVENT.values()):
        s.figure.add_artist(legend_swatch(s, x, 28, c))
    s.text(
        30,
        36,
        "Lower / left = earlier    |    Crossbar: median    |    Capped bar: central 95%    |    Dashed: WGD",
        size=4.9,
    )
    for idx, (key, title) in enumerate(zip(keys, headings)):
        events = (
            s.data["events"]
            .query("panel==@key and display")
            .sort_values("display_index")
        )
        draws = s.data["draws"].query("panel==@key").groupby("noevent").score
        count = len(events)
        ax = s.axis("a", (0.09, 0.085, 0.89, 0.39), idx)
        samples = [draws.get_group(i).to_numpy() for i in events.noevent]
        colors = [EVENT[v] for v in events.event_type]
        centers = np.arange(count)
        violins = ax.violinplot(
            samples, positions=centers, showextrema=False, points=70, widths=0.91
        )
        for b, c in zip(violins["bodies"], colors):
            b.set_facecolor(c)
            b.set_edgecolor(".25")
            b.set_linewidth(0.32)
            b.set_alpha(1)
        ax.vlines(centers, events.score_q025, events.score_q975, lw=0.48, color=".15")
        for col, width in [
            ("score_q025", 0.085),
            ("score_q975", 0.085),
            ("score_median", 0.22),
        ]:
            ax.hlines(
                events[col], centers - width, centers + width, color="#222222", lw=0.42
            )
        ax.axhline(
            events.loc[events.event_type == "WGD", "score_median"].item(),
            ls="--",
            lw=0.55,
            color=".4",
        )
        ax.set_xlim(-0.55, count - 0.45)
        ax.set_title(
            f"{title}   {int(events.n.iloc[0])} tumors", loc="left", fontsize=5.8
        )
        ax.set_ylabel("Ordering score", fontsize=4.9)
        ax.set_xticks(
            centers, events.display_label, rotation=90, ha="center", fontsize=4.2
        )
        ax.tick_params(axis="x", length=0, pad=0.5)
        ax.spines["bottom"].set_visible(False)
        ax.tick_params(axis="y", labelsize=4.3)
        bars = s.axis("a", (0.09, 0.80, 0.89, 0.085), idx)
        bars.bar(centers, events.prevalence, color=colors, width=0.65)
        bars.set(xlim=ax.get_xlim(), ylim=(0, 100))
        bars.set_xticks(
            centers,
            [f"{int(np.floor(p + 0.5))}%" for p in events.prevalence],
            rotation=90,
            fontsize=4,
        )
        bars.set_yticks([0, 100], ["0", "100"], fontsize=4)
        bars.set_ylabel("Tumors (%)", fontsize=4.3)
        bars.tick_params(length=0)
        if key in ("M1_b", "M1_c", "M1_d"):
            group = "DN" + str("bcd".index(key[-1]) + 1)
            comp = (
                s.data["composition"]
                .loc[s.data["composition"].PL_Group == group]
                .sort_values("Subtype_Final")
            )
            strip = s.axis("a", (0.09, 0.978, 0.89, 0.02), idx)
            left = 0
            for row in comp.itertuples():
                strip.barh(
                    [0],
                    [row.n],
                    left=left,
                    color=COLORS.get(row.Subtype_Final, COLORS["BCOR fusion"]),
                )
                left += row.n
            strip.set(xlim=(0, left))
            strip.axis("off")
            dominant = comp.loc[comp.n.idxmax()]
            ax.set_title(
                f"{title}   {left} tumors   ·   {100 * dominant.n / left:.1f}% {dominant.Subtype_Final}",
                loc="left",
                fontsize=5.6,
            )
    if s.n == 1:
        s.text(34, 338, "Molecular subtype composition", size=4.8, weight="bold")
        for i, g in enumerate(SUB + ["BCOR fusion"]):
            s.figure.add_artist(legend_swatch(s, 121 + 33 * i, 338, COLORS[g]))
            s.text(125 + 33 * i, 338, g, size=5)


def atlas(s, letter, groups):
    data = s.data["atlas" + str(s.n)].copy()
    data["group"] = data.group.replace(ALIAS)
    data["category"] = data.category.astype(str)
    cats = [str(i) for i in range(1, 23)] + ["X", "all", "WGD"]
    ax = s.axis(letter, (0.054, 0.18, 0.84, 0.78))
    ax.set_aspect("equal", adjustable="box")
    cmap = LinearSegmentedColormap.from_list(
        "time", ["#117733", "#7FBF7B", "#F7F7F7", "#C9A0CF", "#7B2382"]
    )
    for (group, cat), g in data.groupby(["group", "category"]):
        x, y = cats.index(cat), groups.index(group)
        angle = 90.0
        r = 0.09 + 0.38 * np.sqrt(g.measured.iloc[0] / g.denominator.iloc[0])
        for v in (
            g.sort_values("bin").assign(fraction=g.weight / g.weight.sum()).itertuples()
        ):
            end = angle - 360 * v.fraction
            ax.add_patch(
                Wedge(
                    (x, y),
                    r,
                    end,
                    angle,
                    facecolor=cmap((v.bin + 0.5) / 100),
                    linewidth=0,
                )
            )
            angle = end
    ax.set(xlim=(-0.5, 24.5), ylim=(len(groups) - 0.5, -0.5))
    ax.set_yticks(
        range(len(groups)),
        [
            f"{g}\nn = {data.loc[data.group == g, 'denominator'].iloc[0]}"
            for g in groups
        ],
        fontsize=4.7,
    )
    ax.set_xticks(range(25), cats[:-2] + ["All gains", "WGD"], fontsize=4.7)
    ax.xaxis.tick_top()
    ax.tick_params(length=0)
    for spine in ax.spines.values():
        spine.set_visible(False)
    key = s.axis(letter, (0.93, 0.29, 0.015, 0.48))
    key.imshow(np.linspace(1, 0, 100)[:, None], aspect="auto", cmap=cmap)
    key.set_xticks([])
    key.set_yticks([0, 99], ["Late", "Early"], fontsize=4.2)
    key.yaxis.tick_right()
    key.set_title("Time", fontsize=4.8)
    sizes = s.axis(letter, (0.901, 0.33, 0.023, 0.46))
    sizes.set(xlim=(0, 1), ylim=(0, 3))
    for j, p in enumerate([0.25, 0.5, 1.0]):
        sizes.scatter(
            [0.5],
            [j + 0.5],
            s=34 * (0.09 + 0.38 * np.sqrt(p)) ** 2,
            facecolors="none",
            edgecolors=".4",
            lw=0.4,
        )
    sizes.axis("off")
    x, y, w, h = s.frames[letter][0]
    s.text(x + w * 0.89, y + h * 0.22, "Prevalence", size=4.1)


def chronology(s, letter, family, metric):
    groups = {"ASTRO": ASTRO, "GBM": GBM, "Subtypes": SUB}[family]
    name = "diagnosis" if metric == "Diagnosis" else "timing"
    data = s.data[name].query("family==@family")
    field = "age_at_diagnosis" if name == "diagnosis" else "value"
    if name == "timing":
        data = data.query("metric==@metric")
    q = s.derived[name + "_comparisons"].query("family==@family and metric==@metric")
    qs = [(r.group1, r.group2, r.q) for r in q.itertuples()]
    ax = s.axis(letter, (0.26, 0.14, 0.71, 0.67))
    box(
        ax,
        groups,
        [data.loc[data.group == g, field] for g in groups],
        {
            "MRCA_age": "MRCA age (years)",
            "Diagnosis": "Age at diagnosis (years)",
            "Latency": "Latency (years)",
        }[metric],
        qs,
    )


def clinical(s, cohort):
    groups = ASTRO if cohort == "ASTRO" else GBM
    km = s.data[cohort + "_km"].copy()
    km["group"] = km.group.replace(ALIAS)
    curve = s.derived[cohort + "_curve"].copy()
    curve["group"] = curve.group.replace(ALIAS)
    ax = s.axis("b", (0.16, 0.10, 0.81, 0.55))
    xmax = 168 if cohort == "ASTRO" else 48
    ticks = np.linspace(0, xmax, 5)
    for g in groups:
        c = curve[curve.group == g]
        t = np.r_[0, c.time]
        v = np.r_[1, c.survival]
        ax.step(
            t,
            v,
            where="post",
            color=COLORS[g],
            lw=0.75,
            label=f"{g} (n = {sum(km.group == g)})",
        )
        ax.fill_between(
            t,
            np.r_[1, c.lower],
            np.r_[1, c.upper],
            step="post",
            color=COLORS[g],
            alpha=0.12,
            lw=0,
        )
        cens = c[c.censored > 0]
        ax.plot(cens.time, cens.survival, "|", color=COLORS[g], ms=2, mew=0.4)
    ax.set(
        xlim=(0, xmax),
        ylim=(0, 1.01),
        xticks=ticks,
        xlabel="Overall survival (months)",
        ylabel="Survival probability",
    )
    ax.legend(fontsize=4.6, loc="upper right")
    ax.text(
        0.02,
        0.04,
        f"Log-rank P = {s.data[cohort + '_all_KM_tests'].p_value.item():.3f}",
        transform=ax.transAxes,
        size=4.8,
    )
    risk = s.axis("b", (0.16, 0.77, 0.81, 0.19))
    for i, g in enumerate(groups):
        risk.text(
            -0.04,
            1 - i / (len(groups)),
            g,
            ha="right",
            fontsize=4.8,
            transform=risk.transAxes,
        )
        for j, t in enumerate(ticks):
            risk.text(
                j / 4,
                1 - i / len(groups),
                str(((km.group == g) & (km.os_time >= t)).sum()),
                ha="center",
                fontsize=4.7,
                transform=risk.transAxes,
            )
    risk.axis("off")
    co = s.derived[cohort + "_cox"].copy()
    label = {
        "groupCIC/TERT": "ASTRO-1 vs ASTRO-2",
        "groupC19/20": "GBM-1 vs GBM-2",
        "groupTWR": "GBM-1 vs GBM-3",
        "age10": "Age (per 10 years)",
        "PC1_z": "Ancestry PC1 / SD",
        "PC2_z": "Ancestry PC2 / SD",
        "purity10": "Purity (per 10%)",
        "gradeG3": "Grade 3 vs grade 2",
        "sexMale": "Female vs male" if cohort == "ASTRO" else "Male vs female",
    }
    ax = s.axis("c", (0.47, 0.15, 0.49, 0.66))
    for j, r in enumerate(co.itertuples()):
        inverse = r.term.startswith("group") or (
            cohort == "ASTRO" and r.term == "sexMale"
        )
        v, lo, hi = (
            (1 / r.estimate, 1 / r.hi, 1 / r.lo)
            if inverse
            else (r.estimate, r.lo, r.hi)
        )
        ax.errorbar(
            v,
            j,
            xerr=[[v - lo], [hi - v]],
            fmt="o",
            ms=2.5,
            lw=0.65,
            color="#147D7B" if r.p < 0.05 else "#909090",
        )
    ax.set_yticks(range(len(co)), [label[t] for t in co.term], fontsize=4.9)
    ax.set_xscale("log")
    ax.set_xticks([0.5, 1, 2, 4], ["0.5", "1", "2", "4"])
    ax.invert_yaxis()
    ax.axvline(1, color=".55", ls=":", lw=0.5)
    ax.set_title("Adjusted Cox model")
    ax.set_xlabel("Hazard ratio (95% CI)")
