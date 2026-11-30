"""The browser demo's Python side must agree with the library."""

import importlib.util
import json
import zipfile
from pathlib import Path

import pytest

from swarm_parallax.demo import evaluate, setup

WEB = Path(__file__).resolve().parents[1] / "web"


def load(name):
    spec = importlib.util.spec_from_file_location(name, WEB / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_bridge_matches_library():
    b = load("bridge")
    p = dict(epoch="15:00 UTC", gnss="GPS (8 sats)", turn=5, sv=0.05, d=5, east=100, north=-50)
    full, quick = (json.loads(b.evaluate(json.dumps(p), f)) for f in (True, False))
    ref = evaluate(*setup("15:00 UTC", "GPS (8 sats)", 5.0, 0.05), 5.0, 100, -50, n_mc=300, seed=0)
    assert full["pd"] == pytest.approx(ref["pd_comb"], rel=1e-9) and full["pd"] == quick["pd"]
    assert full["pd_mc"] == ref["pd_mc"] and sum(full["hist"]) == pytest.approx(1.0)
    assert "hist" not in quick


def test_interpolated_curve_is_exact_enough():
    b = load("bridge")
    for gnss, east in (("GPS (8 sats)", 0), ("GPS + Galileo", 300)):
        p = json.dumps(dict(epoch="03:00 UTC", gnss=gnss, turn=0, sv=0.05, d=5, east=east, north=0))
        c = json.loads(b.curve(p))
        for k in range(0, 81, 8):
            q = json.dumps({**json.loads(p), "d": c["km"][k]})
            assert c["pd"][k] == pytest.approx(json.loads(b.evaluate(q, False))["pd"], abs=1e-3)


def test_site_build(tmp_path):
    load("build").build(tmp_path)
    names = zipfile.ZipFile(tmp_path / "app.zip").namelist()
    assert {"bridge.py", "swarm_parallax/detector.py"} <= set(names) and any(n.endswith(".rnx.gz") for n in names)
    assert (tmp_path / "index.html").exists() and (tmp_path / "worker.js").exists()
