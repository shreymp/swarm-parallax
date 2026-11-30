"""Assemble the static demo site: web/ plus a zip of the package.  python web/build.py [out_dir]"""

import shutil
import sys
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
WEB = ROOT / "web"
PKG = ROOT / "src" / "swarm_parallax"


def build(out: Path):
    out.mkdir(parents=True, exist_ok=True)
    for name in ("index.html", "worker.js"):
        shutil.copy(WEB / name, out / name)
    with zipfile.ZipFile(out / "app.zip", "w", zipfile.ZIP_DEFLATED) as z:
        z.write(WEB / "bridge.py", "bridge.py")
        for p in sorted(PKG.rglob("*")):
            if p.is_file() and "__pycache__" not in p.parts:
                z.write(p, p.relative_to(PKG.parent))
    print("built", out, f"({(out / 'app.zip').stat().st_size / 1e6:.1f} MB app.zip)")


if __name__ == "__main__":
    build(Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "_site")
