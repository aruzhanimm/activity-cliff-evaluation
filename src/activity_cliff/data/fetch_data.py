"""Obtain the official MoleculeACE benchmark data at an exact, pinned revision.

Provenance rules enforced here:
  * The upstream revision is pinned to a full 40-character commit SHA, never to a
    moving branch. A shallow clone of ``main`` is not reproducible, because the
    branch advances; the benchmark data itself was corrected several times in 2023.
  * The downloaded archive and every extracted CSV are hashed (SHA-256) and the
    hashes are written to ``data/manifest.json``. ``experiment.py`` re-checks the
    per-file hashes before it runs, so silent data drift cannot go unnoticed.
  * ``git`` is not required. The archive is fetched over HTTPS from codeload, so
    the script works on machines without developer tools installed.

The pinned default is the current head of ``main`` at the time of the audit. It is
newer than release v3.0.0 and includes the 2023 bioactivity corrections and the
2024 addition of the ``y [pEC50/pKi]`` column.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import pathlib
import shutil
import tarfile
import tempfile
import urllib.request

REPOSITORY = "https://github.com/molML/MoleculeACE"
# Head of branch 'main', committed 2025-02-15T09:08:47Z.
DEFAULT_REVISION = "7e6de0bd2968c56589c580f2a397f01c531ede26"
# SHA-256 of the codeload tar.gz for DEFAULT_REVISION, verified during the data audit.
KNOWN_ARCHIVE_SHA256 = {
    "7e6de0bd2968c56589c580f2a397f01c531ede26": "3112ecd7dd6278a6b1bcdc5d46552f10c84cf65fd55d10bf8d99bb886e582443",
}
DATA_SUBPATH = ("MoleculeACE", "Data", "benchmark_data")
N_TARGETS = 30
LICENSE = "MIT (upstream repository); bioactivity data derived from ChEMBL (CC BY-SA 3.0)"


def sha256_file(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def download_archive(revision: str, dest: pathlib.Path) -> str:
    """Fetch the pinned source archive and return its SHA-256."""
    url = f"https://codeload.github.com/molML/MoleculeACE/tar.gz/{revision}"
    with urllib.request.urlopen(url, timeout=300) as response, dest.open("wb") as out:
        shutil.copyfileobj(response, out)
    digest = sha256_file(dest)
    expected = KNOWN_ARCHIVE_SHA256.get(revision)
    if expected is not None and digest != expected:
        raise RuntimeError(
            f"Archive hash mismatch for revision {revision}: expected {expected}, got {digest}. "
            "Refusing to proceed; the upstream archive is not the audited one."
        )
    return digest


def safe_extract(archive: pathlib.Path, target: pathlib.Path) -> pathlib.Path:
    """Extract the archive, rejecting entries that escape the target directory."""
    target.mkdir(parents=True, exist_ok=True)
    with tarfile.open(archive, "r:gz") as tar:
        members = tar.getmembers()
        for member in members:
            resolved = (target / member.name).resolve()
            if not str(resolved).startswith(str(target.resolve())):
                raise RuntimeError(f"Unsafe path in archive: {member.name}")
            if member.issym() or member.islnk():
                raise RuntimeError(f"Unexpected link in archive: {member.name}")
        try:
            tar.extractall(target, filter="data")
        except TypeError:  # Python < 3.11.4 has no extraction filters.
            tar.extractall(target)
    roots = [p for p in target.iterdir() if p.is_dir()]
    if len(roots) != 1:
        raise RuntimeError(f"Expected a single archive root, found {roots}")
    return roots[0]


def locate_benchmark_dir(root: pathlib.Path) -> pathlib.Path:
    """Return the directory holding exactly the 30 official target CSVs."""
    candidate = root.joinpath(*DATA_SUBPATH)
    for base in (candidate, root):
        if base.is_dir() and len(sorted(base.glob("CHEMBL*.csv"))) == N_TARGETS:
            return base
    raise RuntimeError(
        f"Could not locate {N_TARGETS} official CHEMBL*.csv files under {root}. "
        "Note that 'benchmark_data/old' (pre-correction) and 'benchmark_data/raw' "
        "(unprocessed) must not be used as the benchmark source."
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=pathlib.Path, help="Use an existing local folder of official CSVs instead of downloading.")
    parser.add_argument("--data", type=pathlib.Path, default=pathlib.Path("data"))
    parser.add_argument("--revision", default=DEFAULT_REVISION, help="Full 40-character upstream commit SHA.")
    args = parser.parse_args()

    args.data.mkdir(parents=True, exist_ok=True)
    manifest = {
        "repository": REPOSITORY,
        "license": LICENSE,
        "benchmark_subpath": "/".join(DATA_SUBPATH),
        "files": {},
    }

    with tempfile.TemporaryDirectory() as tmp:
        if args.source is not None:
            base = locate_benchmark_dir(args.source)
            manifest["revision"] = "unknown (user-supplied source)"
            manifest["source_path"] = str(args.source.resolve())
            manifest["archive_sha256"] = None
        else:
            revision = args.revision
            if len(revision) != 40 or not all(c in "0123456789abcdef" for c in revision.lower()):
                raise SystemExit(f"--revision must be a full 40-character commit SHA, got {revision!r}")
            archive = pathlib.Path(tmp) / "moleculeace.tar.gz"
            print(f"Downloading {REPOSITORY} at {revision} ...")
            manifest["archive_sha256"] = download_archive(revision, archive)
            manifest["revision"] = revision
            base = locate_benchmark_dir(safe_extract(archive, pathlib.Path(tmp) / "extracted"))

        files = sorted(base.glob("CHEMBL*.csv"))
        if len(files) != N_TARGETS:
            raise RuntimeError(f"Expected {N_TARGETS} official benchmark CSV files, found {len(files)} in {base}")

        for src in files:
            dst = args.data / src.name
            if src.resolve() != dst.resolve():
                shutil.copy2(src, dst)
            manifest["files"][src.name] = sha256_file(dst)

        # The upstream target metadata table carries receptor class and assay type,
        # which the analysis uses for target-family sensitivity checks.
        metadata = base / "metadata" / "datasets.csv"
        if metadata.is_file():
            shutil.copy2(metadata, args.data / "datasets_metadata.csv")
            manifest["files"]["datasets_metadata.csv"] = sha256_file(args.data / "datasets_metadata.csv")

        # The upstream 'old' folder holds the pre-correction release, committed for
        # comparison. It is copied for provenance only and is never used for fitting
        # or evaluation; the audit uses it to quantify what the 2023 correction changed.
        old_dir = base / "old"
        old_files = sorted(old_dir.glob("CHEMBL*.csv")) if old_dir.is_dir() else []
        if old_files:
            target_dir = args.data / "pre_correction"
            target_dir.mkdir(parents=True, exist_ok=True)
            manifest["pre_correction_files"] = {}
            for src in old_files:
                dst = target_dir / src.name
                shutil.copy2(src, dst)
                manifest["pre_correction_files"][src.name] = sha256_file(dst)

    (args.data / "manifest.json").write_text(json.dumps(manifest, indent=2, sort_keys=True))
    print(f"Copied {len(manifest['files'])} files to {args.data}. Revision: {manifest['revision']}")
    print(f"Archive SHA-256: {manifest['archive_sha256']}")


if __name__ == "__main__":
    main()
