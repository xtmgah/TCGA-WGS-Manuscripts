"""Figure frames use the authors' 510-point square manuscript layout."""

import json
from pathlib import Path
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.font_manager import fontManager
from matplotlib.patches import Patch
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
LAYOUT = json.loads((ROOT / "functions/styles/layout.json").read_text())
# A locally installed variable face can share the family name with the static faces.
fontManager.ttflist[:] = [
    entry for entry in fontManager.ttflist if entry.name != "Roboto Condensed"
]
for filename in (
    "RobotoCondensed-Regular.ttf",
    "RobotoCondensed-Bold.ttf",
    "RobotoCondensed-Italic.ttf",
):
    fontManager.addfont(str(ROOT / "functions/fonts" / filename))
plt.rcParams.update(
    {
        "font.family": "Roboto Condensed",
        "font.size": 5.6,
        "axes.titlesize": 6.4,
        "axes.titlepad": 2.2,
        "axes.labelpad": 1,
        "axes.linewidth": 0.42,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "xtick.major.size": 1.6,
        "ytick.major.size": 1.6,
        "xtick.major.width": 0.4,
        "ytick.major.width": 0.4,
        "xtick.major.pad": 1.1,
        "ytick.major.pad": 1.1,
        "legend.frameon": False,
        "legend.fontsize": 5.2,
        "pdf.fonttype": 42,
    }
)
ASTRO = ["ASTRO-1", "ASTRO-2"]
GBM = ["GBM-1", "GBM-2", "GBM-3"]
SUB = ["ASTRO", "OLIGO", "GBM"]
COLORS = dict(
    zip(
        ASTRO + GBM + SUB,
        [
            "#462780",
            "#CB78A1",
            "#773A50",
            "#E78F99",
            "#EE783D",
            "#537E9B",
            "#78988A",
            "#AB3840",
        ],
    )
)
COLORS["BCOR fusion"] = "#8B8396"
EVENT = {
    "Mut": "#30BA60",
    "Gain": "#D90051",
    "LOH": "#328BDB",
    "HD": "#635096",
    "WGD": "#F5A600",
}
ALIAS = {
    **dict(zip(["DN1", "DN2", "DN3"], GBM)),
    **dict(zip(["C19", "C19/20", "TWR"], GBM)),
    **dict(zip(["ASTRO_Group1", "ASTRO_Group2"], ASTRO)),
    **dict(zip(["17p-Amp", "CIC/TERT"], ASTRO)),
}
TITLES = [
    "Genomic event ordering and timing in 814 diffuse glioma specimens",
    "TP53 allele evolution and survival in IDH-mutant astrocytoma",
    "Driver alterations and chromothripsis across astrocytoma histories",
    "Chromosome gain timing and survival across three glioblastoma histories",
    "Mutational heterogeneity, ecDNA oncogenes and RNA states across glioblastoma histories",
]


def qlabel(value):
    return "q < 0.001" if value < 0.001 else f"q = {value:.3f}"


class Sheet:
    def __init__(self, number, tables, derived):
        self.n = number
        self.data = tables
        self.derived = derived
        self.figure = plt.figure(figsize=(510.24 / 72, 510.24 / 72))
        self.frames = LAYOUT[str(number)]
        self.text(
            9, 12, f"Fig. {number}: {TITLES[number - 1]}", size=10.5, weight="bold"
        )
        labels = json.loads(
            (ROOT / "functions/styles/editorial_layout.json").read_text()
        )["letters"]
        for label in labels:
            if label["figure"] == number:
                self.figure.text(
                    label["x"] / 510,
                    1 - label["baseline_y"] / 510,
                    label["label"],
                    size=8.5,
                    weight="bold",
                    va="baseline",
                )

    def text(self, x, y, s, size=5.6, **kwargs):
        return self.figure.text(
            x / 510, 1 - y / 510, s, size=size, va="center", **kwargs
        )

    def axis(self, letter, inset=(0.14, 0.12, 0.81, 0.73), index=0):
        x, y, w, h = self.frames[letter][index]
        left, top, width, height = inset
        return self.figure.add_axes(
            [
                (x + w * left) / 510,
                1 - (y + h * (top + height)) / 510,
                w * width / 510,
                h * height / 510,
            ]
        )

    def legend(self, ax, labels, colors=None, **kwargs):
        colors = colors or [COLORS[g] for g in labels]
        return ax.legend(
            handles=[Patch(facecolor=c, label=g) for g, c in zip(labels, colors)],
            **kwargs,
        )


def box(ax, groups, arrays, ylabel, qs=(), log=False):
    arrays = [np.asarray(a.dropna(), float) for a in arrays]
    b = ax.boxplot(
        arrays,
        patch_artist=True,
        showfliers=False,
        widths=0.52,
        whiskerprops={"lw": 0.55},
        capprops={"lw": 0.55},
        boxprops={"lw": 0.55},
        medianprops={"color": "#333333", "lw": 0.7},
    )
    for patch, g in zip(b["boxes"], groups):
        patch.set_facecolor(COLORS[g])
        patch.set_alpha(0.55)
    ax.set_xticks(
        range(1, len(groups) + 1),
        [f"{g}\nn = {len(a)}" for g, a in zip(groups, arrays)],
        fontsize=4.7,
    )
    ax.set_ylabel(ylabel, fontsize=5.6)
    if log:
        ax.set_yscale("log")
    ax.yaxis.grid(True, color="#e9e9e9", lw=0.38)
    ax.set_axisbelow(True)
    # Reserve the top third for q-value brackets above the data whiskers.
    if qs:
        low, high = ax.get_ylim()
        if log:
            ax.set_ylim(low, high * (high / low) ** 0.58)
        else:
            ax.set_ylim(low, high + (high - low) * 0.62)
        for i, (g1, g2, q) in enumerate(qs):
            x1, x2 = sorted([groups.index(g1) + 1, groups.index(g2) + 1])
            y = 0.66 + i * 0.12
            trans = ax.get_xaxis_transform()
            ax.plot(
                [x1, x1, x2, x2],
                [y - 0.02, y, y, y - 0.02],
                color=".35",
                lw=0.35,
                transform=trans,
            )
            ax.text(
                (x1 + x2) / 2,
                y + 0.018,
                qlabel(q),
                size=4.45,
                ha="center",
                transform=trans,
            )
