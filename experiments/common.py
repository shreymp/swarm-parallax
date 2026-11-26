"""Shared configuration for the experiment scripts."""

from __future__ import annotations

import json
import sys
from datetime import datetime
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
import os
os.environ.setdefault("MPLCONFIGDIR", str(ROOT / ".mplcache"))
sys.path.insert(0, str(ROOT / "src"))

from swarm_parallax.scenario import Scenario  # noqa: E402

RESULTS = ROOT / "results"
FIGS = RESULTS / "figures"
FIGS.mkdir(parents=True, exist_ok=True)

EPOCHS = {"03:00": datetime(2026, 10, 1, 3), "15:00": datetime(2026, 10, 1, 15)}
CONFIGS = {
    "gps8": dict(systems=("G",), max_sats=8),          # paper baseline (Tables 3, 4, S2, 6)
    "gps_gal": dict(systems=("G", "E"), max_sats=None),  # paper Sec. 7.5 setting
}
MANOEUVRES = {
    "straight": dict(turn_rate_deg=0.0),
    "turn5": dict(turn_rate_deg=5.0),
    "turn10": dict(turn_rate_deg=10.0),
}


def scenario(config="gps8", epoch="03:00", manoeuvre="straight", **kw) -> Scenario:
    return Scenario(**{"t0_utc": EPOCHS[epoch], **CONFIGS[config], **MANOEUVRES[manoeuvre], **kw})


def save_json(name, obj):
    p = RESULTS / f"{name}.json"
    p.write_text(json.dumps(obj, indent=2, default=lambda o: o.tolist() if hasattr(o, "tolist") else float(o)))
    print("wrote", p.relative_to(ROOT))
