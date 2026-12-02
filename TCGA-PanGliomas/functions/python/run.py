"""Draw revised Figures 1–5 from versioned tables and verify against the manuscript."""

import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[2]
PANELS = ["abcdefg", "abcdefgh", "abcdefghijk", "abcde", "abcdefghijklmno"]
REFERENCE_SHA = "0d0d16e5db7ec4f9d63f80e81bc2d7af09d5066862ed4bb8e9bfb84e39c69911"


def inputs(directory, public=False):
    with (ROOT / "data/manifest.tsv").open() as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    found = {}
    for row in rows:
        private = row["tier"] == "external"
        if private and public:
            continue
        path = (
            directory / "files" / Path(row["path"]).name
            if private
            else ROOT / row["path"]
        )
        if not path.is_file():
            raise FileNotFoundError(
                f"{row['id']} is missing. See data/external/README.md for the December bundle."
            )
        if hashlib.sha256(path.read_bytes()).hexdigest() != row["sha256"]:
            raise ValueError(f"Input version mismatch: {path}")
        found[row["id"]] = path
    return found


def ordering_tests(data, out):
    import numpy as np

    panels = {
        "ASTRO-1": "M2_a",
        "ASTRO-2": "M2_b",
        "GBM-1": "M4_a",
        "GBM-2": "M4_b",
        "GBM-3": "M4_c",
    }
    draws = {
        k: v.pivot(index="realization", columns="noevent", values="score")
        for k, v in data["draws"].groupby("panel")
    }
    results = {}
    for name in ("astro_order", "gbm_order"):
        table = data[name].copy()
        for idx, row in table.iterrows():
            scores = draws[panels[row.group]]
            ids = (
                row.event_ids.split(",")
                if name == "astro_order"
                else [row.event_id, row.gain_event_id]
            )
            count = (
                0
                if "absent" in ids
                else int(
                    (np.diff(scores[[int(k) for k in ids]], axis=1) > 0)
                    .all(axis=1)
                    .sum()
                )
            )
            expected = (
                row.realizations_in_order if name == "astro_order" else row.before
            )
            if (
                len(scores) != 1000
                or count != expected
                or abs(100 * count / len(scores) - row.percentage) > 1e-8
            ):
                raise ValueError(f"{name} ordering mismatch at row {idx + 1}")
            table.loc[idx, "percentage"] = 100 * count / len(scores)
        table.to_csv(out / (name + ".tsv"), sep="\t", index=False)
        results[name] = len(table)
    return results


def verify(directory, numbers, editorial):
    import pymupdf as pdf
    from figure_style import TITLES

    reference = ROOT / "reference/main_figures.pdf"
    if hashlib.sha256(reference.read_bytes()).hexdigest() != REFERENCE_SHA:
        raise ValueError("Reference edition mismatch")
    results = {}
    from PIL import Image, ImageDraw

    with (
        pdf.open(reference) as ref,
        pdf.open(directory / "figures/main_figures.pdf") as combined,
    ):
        if len(ref) != 5 or len(combined) != len(numbers):
            raise ValueError("Unexpected page count")
        for index, n in enumerate(numbers):
            with pdf.open(directory / f"figures/Figure_{n}.pdf") as one:
                p = one[0]
                target = ref[n - 1]
                rendered = p.get_text()
                expected = target.get_text()
                title = "Fig. " + str(n) + ": " + TITLES[n - 1]
                if title not in rendered or title not in expected:
                    raise ValueError(f"Figure {n} title differs")

                def letters(page):
                    return sorted(
                        span["text"]
                        for block in page.get_text("dict")["blocks"]
                        for line in block.get("lines", [])
                        for span in line["spans"]
                        if len(span["text"]) == 1
                        and span["text"].islower()
                        and "Bold" in span["font"]
                        and 8 <= span["size"] <= 9
                    )

                actual = letters(p)
                if actual != list(PANELS[n - 1]):
                    raise ValueError(f"Figure {n}: panel letters {actual}")
                # Editorial PDFs retain some superseded text under opaque patches.
                # Verify the current panel list against the publication index as well.
                with (ROOT / "reference/panel_source_index.tsv").open() as stream:
                    ids = {
                        r["panel_or_analysis"]
                        for r in csv.DictReader(stream, delimiter="\t")
                    }
                if {f"{n}{a}" for a in actual} != {
                    k for k in ids if k.startswith(str(n))
                }:
                    raise ValueError("Index differs")
                pix = p.get_pixmap(dpi=150)
                if pix.samples != combined[index].get_pixmap(dpi=150).samples:
                    raise ValueError("Combined page differs")
                target_pix = target.get_pixmap(dpi=150)
                if (pix.width, pix.height) != (target_pix.width, target_pix.height):
                    raise ValueError("Canvas differs")
                images = [
                    Image.frombytes("RGB", (pm.width, pm.height), pm.samples)
                    for pm in (target_pix, pix)
                ]
                pair = Image.new("RGB", (pix.width * 2, pix.height + 26), "white")
                for j, im in enumerate(images):
                    pair.paste(im, (j * pix.width, 26))
                draw = ImageDraw.Draw(pair)
                for j, label in enumerate(["Manuscript", "From analysis data"]):
                    draw.text((j * pix.width + 12, 6), label, fill="black")
                pair.save(directory / f"verification/Figure_{n}_comparison.png")
                raster_digest = hashlib.sha256(pix.samples).hexdigest()
                reviewed = json.loads((ROOT / "tests/reviewed_redraw.json").read_text())
                if raster_digest != reviewed[str(n)]:
                    raise ValueError(
                        f"Figure {n} differs from the reviewed data redraw at 150 dpi"
                    )
                results[str(n)] = {
                    "panels": actual,
                    "title": title,
                    "combined_pixels_match": True,
                    "data_render_pixel_sha256_150dpi": raster_digest,
                }
    if editorial:
        from editorial_review import compare_pages

        results["manuscript_layout"] = compare_pages(reference, directory, numbers)
    return results


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data-dir", type=Path, default=ROOT / "data/external")
    p.add_argument("--output-dir", type=Path, default=ROOT / "outputs")
    p.add_argument("--figures", default="1-5")
    p.add_argument("--rscript", default=os.getenv("PANGLIOMA_RSCRIPT", "Rscript"))
    for flag in ("check-inputs", "check-public-inputs", "verify", "render-reports"):
        p.add_argument("--" + flag, action="store_true")
    p.add_argument(
        "--data-only",
        action="store_true",
        help="Draw from numeric inputs only; omit the editorial assembly.",
    )
    args = p.parse_args()
    paths = inputs(args.data_dir, args.check_public_inputs)
    editorial = not (args.data_only or args.check_public_inputs)
    if editorial:
        panel_dir = args.data_dir / "editorial"
        for obj in json.loads(
            (ROOT / "functions/styles/editorial_layout.json").read_text()
        )["objects"]:
            path = panel_dir / obj["file"]
            if (
                not path.is_file()
                or hashlib.sha256(path.read_bytes()).hexdigest() != obj["sha256"]
            ):
                raise ValueError(
                    f"Missing or mismatched manuscript component {path.name}. See data/external/README.md, or use --data-only."
                )
    if args.check_public_inputs or args.check_inputs:
        print(f"PASS: {len(paths)} checked inputs")
        return
    chosen = set()
    for item in args.figures.split(","):
        ends = list(map(int, item.split("-")))
        if len(ends) > 2 or not 1 <= ends[0] <= ends[-1] <= 5:
            p.error("--figures must be within 1–5")
        chosen.update(range(ends[0], ends[-1] + 1))
    numbers = sorted(chosen)
    out = args.output_dir.resolve()
    if out == ROOT or any(
        out.is_relative_to(ROOT / name)
        for name in (
            "data",
            "reference",
            "Rscripts",
            "functions",
            "docs",
            "tests",
            "environment",
        )
    ):
        p.error("Use a separate directory for generated outputs.")
    out.mkdir(exist_ok=True, parents=True)
    os.environ.setdefault("MPLCONFIGDIR", str(out / ".cache/matplotlib"))
    os.environ.setdefault("XDG_CACHE_HOME", str(out / ".cache"))
    import pandas as pd
    import pymupdf as pdf
    import matplotlib.pyplot as plt
    from figure_style import Sheet
    from astro_figures import fig1, fig2, fig3, fig4
    from gbm_figure import fig5

    with tempfile.TemporaryDirectory(dir=out) as work:
        stage = Path(work)
        for sub in ("figures", "tables", "verification", "manuscript_layout"):
            (stage / sub).mkdir()
        with (stage / "paths.tsv").open("w") as f:
            writer = csv.writer(f, delimiter="\t")
            writer.writerow(["id", "file"])
            writer.writerows(paths.items())
        subprocess.run(
            [
                args.rscript,
                "--vanilla",
                str(ROOT / "functions/R/revision_statistics.R"),
                str(stage / "paths.tsv"),
                str(stage / "tables"),
            ],
            check=True,
        )
        data = {
            key: pd.read_csv(
                path,
                sep="\t",
                keep_default_na=False,
                na_values=["", "NA", "NaN"],
                float_precision="round_trip",
            )
            for key, path in paths.items()
        }
        from figure5_checks import gain_tests, check_ecdna

        checks = ordering_tests(data, stage / "tables")
        gain_tests(data).to_csv(stage / "tables/gain_tests.tsv", sep="\t", index=False)
        ec_checks = check_ecdna(data)
        derived = {
            f.stem: pd.read_csv(f, sep="\t") for f in (stage / "tables").glob("*.tsv")
        }
        with pdf.open() as combined:
            for n in numbers:
                sheet = Sheet(n, data, derived)
                [fig1, fig2, fig3, fig4, fig5][n - 1](sheet)
                path = stage / f"figures/Figure_{n}.pdf"
                sheet.figure.savefig(path)
                plt.close(sheet.figure)
                with pdf.open(path) as page:
                    page[0].get_pixmap(dpi=150).save(str(path.with_suffix(".png")))
                    combined.insert_pdf(page)
            combined.save(stage / "figures/main_figures.pdf", garbage=4, deflate=True)
        result = {
            "data_revision": "2026-12-01",
            "figures": numbers,
            "checked_inputs": len(paths),
            "ordering_comparisons": checks,
            "ecDNA": ec_checks,
        }
        result["editorial_assembly"] = editorial
        if editorial:
            from assemble_editorial import assemble

            path = stage / "manuscript_layout/main_figures.pdf"
            assemble(panel_dir, path, numbers)
            with pdf.open(path) as assembled:
                for i, n in enumerate(numbers):
                    page = assembled[i]
                    page.get_pixmap(dpi=150).save(str(path.parent / f"Figure_{n}.png"))
                    with pdf.open() as single:
                        single.insert_pdf(assembled, from_page=i, to_page=i)
                        single.save(
                            path.parent / f"Figure_{n}.pdf", garbage=4, deflate=True
                        )
        if args.verify:
            result["verification"] = verify(stage, numbers, editorial)
        (stage / "run_manifest.json").write_text(json.dumps(result, indent=2) + "\n")
        for sub in ("figures", "tables", "verification", "manuscript_layout"):
            (out / sub).mkdir(exist_ok=True)
            for file in (stage / sub).iterdir():
                file.replace(out / sub / file.name)
        (stage / "run_manifest.json").replace(out / "run_manifest.json")
    if args.render_reports:
        subprocess.run(
            [args.rscript, "--vanilla", str(ROOT / "functions/R/reports.R"), str(out)],
            check=True,
        )
    print("Generated " + str(out / "figures/main_figures.pdf"))


if __name__ == "__main__":
    main()
