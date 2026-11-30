"""Fetch the inputs this reproduction needs and verify them by SHA-256.

  * IGS merged broadcast navigation file (GPS+Galileo+...) for 2026-10-01 (DOY 274), from BKG's
    no-login IGS mirror;
  * the paper's PDF and LaTeX source from arXiv (for checking numbers; not redistributed).

Downloads go into data/ in separate folders; nothing fetched is executed. Only the ephemeris is needed
to run the code: --ephemeris-only skips the paper.
"""

import hashlib
import sys
import tarfile
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
FILES = [
    ("https://igs.bkg.bund.de/root_ftp/IGS/BRDC/2026/274/BRDC00IGS_R_20262740000_01D_MN.rnx.gz",
     ROOT / "data/ephemeris/BRDC00IGS_R_20262740000_01D_MN.rnx.gz",
     "34d4e2edab82ef80d2fc044ffe464b97376a74c835ece0d799db6bc2c6ee1fc9"),
    ("https://arxiv.org/pdf/2611.26023v1", ROOT / "data/paper/pdf/2611.26023v1.pdf",
     "279391ab7f5d619f3bdd3532060e4f2fe41261aa84f660ee19937e4bc5ff4c1a"),
    ("https://arxiv.org/src/2611.26023v1", ROOT / "data/paper/src_tar/arXiv-2611.26023v1.tar.gz",
     "cf59b8a67872adfadbf56af5d975234a6405e9ed925f0ba08d549c0f90a2bd69"),
]


def sha256(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
    ephemeris_only = "--ephemeris-only" in sys.argv[1:]
    for url, dest, digest in FILES[:1] if ephemeris_only else FILES:
        if dest.exists() and sha256(dest) == digest:
            print("ok     ", dest.relative_to(ROOT))
            continue
        dest.parent.mkdir(parents=True, exist_ok=True)
        print("fetch  ", url)
        with urllib.request.urlopen(url, timeout=120) as r:
            dest.write_bytes(r.read())
        got = sha256(dest)
        if got != digest:
            dest.unlink()
            sys.exit(f"SHA-256 mismatch for {dest.name}: {got}")
        print("ok     ", dest.relative_to(ROOT))
    if ephemeris_only:
        return
    # extract the LaTeX source safely (plain files only, no absolute paths or '..')
    tar = ROOT / "data/paper/src_tar/arXiv-2611.26023v1.tar.gz"
    out = ROOT / "data/paper/src"
    with tarfile.open(tar) as tf:
        for m in tf.getmembers():
            if not (m.isfile() or m.isdir()) or m.name.startswith("/") or ".." in Path(m.name).parts:
                sys.exit(f"refusing unsafe tar member {m.name}")
        tf.extractall(out, filter="data")
    print("extracted paper source to", out.relative_to(ROOT))


if __name__ == "__main__":
    main()
