"""Check the public tables, final figures, captions, and report images after a five-figure build."""

import base64
import csv
import gzip
import hashlib
import json
import re
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "functions/python"))
from run import PANELS, REFERENCE_SHA, inputs


def main():
    outputs = ROOT / "outputs"
    manifest = json.loads((outputs / "run_manifest.json").read_text())
    if manifest["figures"] != [1, 2, 3, 4, 5] or not manifest["editorial_assembly"]:
        raise ValueError("Run all five figures with --verify --render-reports first.")
    public = inputs(ROOT / "data/external", public=True)
    if len(public) != 36 or manifest["checked_inputs"] != 56:
        raise ValueError("Unexpected input inventory.")
    with (ROOT / "data/manifest.tsv").open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    barcode = re.compile(rb"TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}", re.IGNORECASE)
    for row in rows:
        if row["tier"] == "processed":
            plain = gzip.decompress(public[row["id"]].read_bytes())
            if barcode.search(plain) or len(plain.splitlines()) != 1 + int(row["rows"]):
                raise ValueError(f"Aggregate file failed inventory check: {row['id']}")
    reference = ROOT / "reference/main_figures.pdf"
    if hashlib.sha256(reference.read_bytes()).hexdigest() != REFERENCE_SHA:
        raise ValueError("Unexpected reference edition.")
    import pymupdf as pdf

    with pdf.open(reference) as document:
        if document.embfile_count() or any(
            barcode.search(page.get_text().encode()) for page in document
        ):
            raise ValueError(
                "Unexpected identifiers or attachments in public reference."
            )
    for figure, letters in enumerate(PANELS, 1):
        result = manifest["verification"][str(figure)]
        if result["panels"] != list(letters) or not result["combined_pixels_match"]:
            raise ValueError(f"Figure {figure} failed panel checks.")
        report = (ROOT / f"Rscripts/Fig{figure}.html").read_bytes()
        for layout in ("figures", "manuscript_layout"):
            image = (outputs / layout / f"Figure_{figure}.png").read_bytes()
            if base64.b64encode(image) not in report:
                raise ValueError(
                    f"Figure {figure} report is missing its {layout} preview."
                )
        if barcode.search(report) or b"/Users/" in report or b"/private/tmp/" in report:
            raise ValueError(
                f"Unexpected local path or identifier in Figure {figure} report."
            )
    data_report = (ROOT / "Rscripts/data_format.html").read_text()
    if "Analysis tables" not in data_report or "ecDNA" not in data_report:
        raise ValueError("Data-format report is missing the December inventory.")
    print("PASS: public inventory, reference, 46 panel labels and ten report previews.")


if __name__ == "__main__":
    main()
