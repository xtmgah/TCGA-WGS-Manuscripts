"""Build the local release and author-request archives from their verified inventories."""

import csv
import gzip
import hashlib
import io
import json
import os
import tarfile
import tempfile

from pathlib import Path

from run import ROOT, inputs

RELEASE = "2026-12-01"


def write_archive(destination, entries):
    """Sort members and fix headers so an identical release has an identical digest."""
    with tempfile.TemporaryDirectory(dir=destination.parent) as work:
        staged_path = Path(work) / destination.name
        with staged_path.open("wb") as staged:
            with gzip.GzipFile(
                filename="", mode="wb", fileobj=staged, mtime=0
            ) as compressed:
                with tarfile.open(fileobj=compressed, mode="w") as archive:
                    for source, name in sorted(entries, key=lambda item: item[1]):
                        if source.is_symlink() or not source.is_file():
                            raise ValueError(f"Expected a regular file at {source}")
                        contents = source.read_bytes()
                        header = tarfile.TarInfo(name)
                        header.size = len(contents)
                        header.mode = 0o644
                        archive.addfile(header, io.BytesIO(contents))
        os.replace(staged_path, destination)
    return {
        "file": destination.name,
        "members": len(entries),
        "bytes": destination.stat().st_size,
        "sha256": hashlib.sha256(destination.read_bytes()).hexdigest(),
    }


def main():
    external = ROOT / "data/external"
    tables = inputs(external)
    with (ROOT / "data/manifest.tsv").open() as handle:
        manifest = list(csv.DictReader(handle, delimiter="\t"))
    private = [
        (tables[row["id"]], "files/" + tables[row["id"]].name)
        for row in manifest
        if row["tier"] == "external"
    ]
    objects = json.loads((ROOT / "functions/styles/editorial_layout.json").read_text())[
        "objects"
    ]
    for obj in objects:
        path = external / "editorial" / obj["file"]
        if hashlib.sha256(path.read_bytes()).hexdigest() != obj["sha256"]:
            raise ValueError(f"Editorial component differs from manifest: {path.name}")
        private.append((path, "editorial/" + path.name))

    public = [
        ROOT / name
        for name in (
            "README.md",
            ".gitignore",
            "requirements.txt",
            "data/README.md",
            "data/external/README.md",
            "data/manifest.tsv",
            "data/source_archives.json",
        )
    ]
    public.extend(tables[row["id"]] for row in manifest if row["tier"] == "processed")
    directories = {
        "Rscripts": {".R", ".Rmd", ".html"},
        "functions": {".R", ".py", ".md", ".json", ".ttf", ".txt"},
        "environment": {".yml", ".json"},
        "docs": {".md"},
        "reference": {".pdf", ".tsv", ".txt"},
        "tests": {".json", ".py"},
    }
    for folder, allowed in directories.items():
        public.extend(
            p for p in (ROOT / folder).rglob("*") if p.suffix in allowed and p.is_file()
        )
    destination = ROOT / ".local/bundles"
    destination.mkdir(parents=True, exist_ok=True)
    packages = [
        write_archive(
            destination / "TCGA-PanGliomas-code.tar.gz",
            [(p, p.relative_to(ROOT).as_posix()) for p in public],
        ),
        write_archive(
            destination / f"panglioma-request-data-{RELEASE}.tar.gz", private
        ),
    ]
    report = {"revision": RELEASE, "archives": packages}
    (destination / "bundle_manifest.json").write_text(
        json.dumps(report, indent=2) + "\n"
    )
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
