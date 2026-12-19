#!/usr/bin/env python3
"""Build separate checksummed source and offline-portal ZIPs without running analyses."""

import argparse
import hashlib
from io import BytesIO
from pathlib import Path
import subprocess
from zipfile import ZIP_DEFLATED, ZipFile

MANIFEST = "SHA256SUMS.txt"
PORTAL_FILES = ("README.md", "app.js", "index.html", "plotly.min.js", "styles.css")
PORTAL_DATA = (
    "cells_35047.json",
    "featureplot_44genes.json",
    "genes_32285.json",
    "qc_bundle.json",
    "translational_bundle.json",
)
ROOT = Path(__file__).resolve().parents[1]


def manifest(files):
    return "".join(
        f"{hashlib.sha256(data).hexdigest()}  {name}\n"
        for name, data in sorted(files.items())
    ).encode("utf-8")


def write_package(path, files):
    with ZipFile(path, "x", ZIP_DEFLATED) as archive:
        for name, data in sorted(files.items()):
            archive.writestr(name, data)
        archive.writestr(MANIFEST, manifest(files))
    with ZipFile(path) as archive:
        packaged = {name: archive.read(name) for name in files}
        if manifest(packaged) != archive.read(MANIFEST):
            raise ValueError(f"Packaged files failed checksum verification: {path}")


def source_files(ref):
    result = subprocess.run(
        ["git", "archive", "--format=zip", ref, "--"],
        cwd=ROOT,
        check=True,
        stdout=subprocess.PIPE,
    )
    with ZipFile(BytesIO(result.stdout)) as archive:
        return {
            entry.filename: archive.read(entry)
            for entry in archive.infolist()
            if not entry.is_dir()
            and entry.filename != MANIFEST
            and not entry.filename.startswith("offline_portal/data/")
        }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ref", default="HEAD", help="Git commit or tag to package")
    parser.add_argument(
        "--portal-data", type=Path, required=True, help="Directory with the five existing JSON bundles"
    )
    parser.add_argument("--out", type=Path, required=True, help="New output directory")
    args = parser.parse_args()
    if args.out.exists():
        parser.error("output directory already exists")
    try:
        source = source_files(args.ref)
        portal = {name: source[f"offline_portal/{name}"] for name in PORTAL_FILES}
        portal.update(
            {f"data/{name}": (args.portal_data / name).read_bytes() for name in PORTAL_DATA}
        )
    except (KeyError, OSError, subprocess.CalledProcessError) as exc:
        parser.error(f"missing or unreadable release input: {exc}")
    args.out.mkdir(parents=True)
    write_package(args.out / "TBI-HippoAtlas-source.zip", source)
    write_package(args.out / "TBI-HippoAtlas-offline-portal.zip", portal)


if __name__ == "__main__":
    main()
