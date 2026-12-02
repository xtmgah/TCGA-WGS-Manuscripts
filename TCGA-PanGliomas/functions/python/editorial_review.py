"""Compare separately assembled pages and individual manuscript panel frames."""

import hashlib
import json
from pathlib import Path

import numpy as np
import pymupdf as pdf
from PIL import Image

ROOT = Path(__file__).resolve().parents[2]


def compare_pages(reference, output, numbers):
    layout = json.loads((ROOT / "functions/styles/layout.json").read_text())
    results = {}
    reviewed_path = ROOT / "tests/reviewed_editorial.json"
    reviewed = json.loads(reviewed_path.read_text())
    with (
        pdf.open(reference) as target,
        pdf.open(output / "manuscript_layout/main_figures.pdf") as actual,
    ):
        for idx, n in enumerate(numbers):
            record = {}
            for dpi in (150, 300):
                pair = [p.get_pixmap(dpi=dpi) for p in (target[n - 1], actual[idx])]
                arrays = [
                    np.frombuffer(p.samples, np.uint8).reshape(p.height, p.width, 3)
                    for p in pair
                ]
                mask = (
                    np.max(np.abs(arrays[0].astype(np.int16) - arrays[1]), axis=2) > 16
                )
                regions = {}
                for letter, boxes in layout[str(n)].items():
                    total = changed = 0
                    for x, y, w, h in boxes:
                        region = mask[
                            round(y / 510 * mask.shape[0]) : round(
                                (y + h) / 510 * mask.shape[0]
                            ),
                            round(x / 510 * mask.shape[1]) : round(
                                (x + w) / 510 * mask.shape[1]
                            ),
                        ]
                        total += region.size
                        changed += region.sum()
                    regions[letter] = float(changed / total)
                digest = hashlib.sha256(pair[1].samples).hexdigest()
                if digest != reviewed[str(n)][str(dpi)]:
                    raise ValueError(
                        f"Figure {n} at {dpi} dpi differs from the reviewed manuscript assembly"
                    )
                record[str(dpi)] = {
                    "pixel_sha256": digest,
                    "material_pixel_fraction": float(mask.mean()),
                    "panels": regions,
                }
                if dpi == 150:
                    viz = np.full((*mask.shape, 3), 255, np.uint8)
                    viz[mask] = [210, 40, 45]
                    Image.fromarray(viz).save(
                        output / f"verification/Figure_{n}_manuscript_difference.png"
                    )
            results[str(n)] = record
    return results
