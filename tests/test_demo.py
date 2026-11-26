"""Smoke test for the demo's compute path (the widgets themselves need a live kernel)."""

from swarm_parallax.demo import detection_map, evaluate, setup


def test_evaluate_runs():
    g, det = setup("15:00 UTC", "GPS (8 sats)", 5.0, 0.005)
    res = evaluate(g, det, 5.0, 0.0, 0.0, n_mc=50)
    assert res["pd_comb"] > 0.99 and res["pd_mc"] > 0.95
    assert abs(res["bowl"]).max() > 0.01              # centimetre-level pattern in the residual
    far = evaluate(g, det, 100.0, 0.0, 0.0, n_mc=50)
    assert far["lam"] < res["lam"] / 300               # ~ (100/5)^2 = 400x weaker


def test_map_small():
    ax, pd = detection_map("15:00 UTC", "GPS (8 sats)", 0.0, 0.05, 5.0, half_km=0.25, cell_m=250.0)
    assert pd.shape == (3, 3) and pd.min() >= 0 and pd.max() <= 1
    assert pd[1, 1] == pd.min()                        # hardest case: R on the swarm centre
