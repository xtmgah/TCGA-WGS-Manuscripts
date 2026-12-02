"""Assemble the separate, editable manuscript panel exports in publication order."""

import argparse
import hashlib
import json
from pathlib import Path
import pymupdf as pdf

ROOT = Path(__file__).resolve().parents[2]


def assemble(panel_directory, output, numbers=range(1, 6)):
    layout = json.loads((ROOT / "functions/styles/editorial_layout.json").read_text())
    pages = pdf.open()
    for n in numbers:
        sheet = pdf.open()
        page = sheet.new_page(width=510, height=510)
        for obj in layout["objects"]:
            if obj["figure"] != n:
                continue
            panel = panel_directory / obj["file"]
            if hashlib.sha256(panel.read_bytes()).hexdigest() != obj["sha256"]:
                raise ValueError(f"Panel version mismatch: {panel.name}")
            x, y, w, h = [obj[k] for k in ("x", "y", "width", "height")]
            with pdf.open(panel) as src:
                box = pdf.Rect(x, y, x + w, y + h)
                # Figure 4 kept the scaled clinical column when the ordering/timing rows were replaced.
                if n == 4 and obj["file"].startswith(
                    ("Figure_4_b", "Figure_4_c", "Figure_4_pl_key")
                ):
                    box = box * pdf.Matrix(510.24 / 510, 510.24 / 510)
                page.show_pdf_page(box, src, 0, keep_proportion=False)
        for item in layout["texts"] + layout["letters"]:
            if item["figure"] != n:
                continue
            if "label" in item:
                xy = (item["x"], item["baseline_y"])
                font = "RobotoCondensed-Bold"
                value = item["label"]
                color = 0
            else:
                xy = item.get(
                    "target_glyph_origin",
                    (item["x"] + 1.32, item["y"] + item["size"] * 1.12),
                )
                font = item["font"]
                value = item["value"]
                color = item["color"]
            rgb = tuple(((color >> shift) & 255) / 255 for shift in (16, 8, 0))
            page.insert_text(
                xy,
                value,
                fontname=font,
                fontfile=str(ROOT / "functions/fonts" / (font + ".ttf")),
                fontsize=item["size"],
                color=rgb,
            )
        out = pages.new_page(width=510.24, height=510.24)
        target = out.rect if n <= 3 else pdf.Rect(0, 0, 510, 510)
        out.show_pdf_page(target, sheet)
        sheet.close()
    output.parent.mkdir(parents=True, exist_ok=True)
    pages.subset_fonts()
    pages.save(output, garbage=4, deflate=True)
    pages.close()


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("panels", type=Path)
    p.add_argument("output", type=Path)
    a = p.parse_args()
    assemble(a.panels, a.output)
