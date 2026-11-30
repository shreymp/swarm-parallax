"""Optional downloads. The code and tests need none of them: the 2026-10-01 orbit file is in the repo.

    python scripts/fetch_data.py --date 2026-10-02   # another day's IGS broadcast file, from BKG
    python scripts/fetch_data.py --paper             # the paper's PDF and LaTeX source, from arXiv

Downloads go into data/ (git-ignored); nothing fetched is executed. The paper is checked against pinned
SHA-256 values. Another day's orbit file can't be pinned in advance: it is checked for usable GPS
records on that day, and its hash is printed so you can record it.
"""

import argparse
import hashlib
import http.client
import sys
import tarfile
import time
import urllib.request
from datetime import date
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PAPER = [
    ("https://arxiv.org/pdf/2611.26023v1", ROOT / "data/paper/pdf/2611.26023v1.pdf",
     "279391ab7f5d619f3bdd3532060e4f2fe41261aa84f660ee19937e4bc5ff4c1a"),
    ("https://arxiv.org/src/2611.26023v1", ROOT / "data/paper/src_tar/arXiv-2611.26023v1.tar.gz",
     "cf59b8a67872adfadbf56af5d975234a6405e9ed925f0ba08d549c0f90a2bd69"),
]


def sha256(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def download(url: str, dest: Path):
    dest.parent.mkdir(parents=True, exist_ok=True)
    for attempt in range(1, 5):
        print("fetch  ", url)
        try:
            with urllib.request.urlopen(url, timeout=120) as r:
                dest.write_bytes(r.read())       # written only once the whole body has arrived
            return
        except (OSError, http.client.HTTPException) as e:
            print(f"  attempt {attempt} failed: {e!r}")
            time.sleep(2 * attempt)
    sys.exit(f"could not download {url}")


def fetch_paper():
    for url, dest, digest in PAPER:
        if not (dest.exists() and sha256(dest) == digest):
            download(url, dest)
            got = sha256(dest)
            if got != digest:
                dest.unlink()
                sys.exit(f"SHA-256 mismatch for {dest.name}: {got}")
        print("ok     ", dest.relative_to(ROOT))
    # extract the LaTeX source safely (plain files only, no absolute paths or '..')
    tar = PAPER[1][1]
    out = ROOT / "data/paper/src"
    with tarfile.open(tar) as tf:
        for m in tf.getmembers():
            if not (m.isfile() or m.isdir()) or m.name.startswith("/") or ".." in Path(m.name).parts:
                sys.exit(f"refusing unsafe tar member {m.name}")
        tf.extractall(out, filter="data")
    print("extracted paper source to", out.relative_to(ROOT))


def fetch_day(day: date):
    from swarm_parallax.rinex import read_nav
    doy = f"{day.timetuple().tm_yday:03d}"
    name = f"BRDC00IGS_R_{day.year}{doy}0000_01D_MN.rnx.gz"
    dest = ROOT / "data/ephemeris" / name
    if not dest.exists():
        download(f"https://igs.bkg.bund.de/root_ftp/IGS/BRDC/{day.year}/{doy}/{name}", dest)
    try:
        n = sum(r.toc.date() == day for r in read_nav(dest, ("G",)))
    except Exception as e:
        dest.unlink()
        sys.exit(f"{name} is not a readable RINEX 3 file: {e}")
    if n == 0:
        dest.unlink()
        sys.exit(f"{name} has no GPS records on {day}")
    print(f"ok      {dest.relative_to(ROOT)}  ({n} GPS records)  sha256 {sha256(dest)}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--date", type=date.fromisoformat, help="YYYY-MM-DD")
    ap.add_argument("--paper", action="store_true")
    a = ap.parse_args()
    if not (a.date or a.paper):
        ap.print_help()
    if a.date:
        fetch_day(a.date)
    if a.paper:
        fetch_paper()


if __name__ == "__main__":
    main()
