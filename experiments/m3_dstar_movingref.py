"""Table 3 turn rows with the H1 family referenced to the planned swarm-centre trajectory
(extension; the pre-registered default uses a fixed reference point). Closed-form d* from lambda at
5 km (agrees with the interpolated value to <1%, see m3_analytic)."""
import numpy as np
from common import save_json, scenario
from swarm_parallax.scenario import Geometry
from swarm_parallax.detector import Detector, lambda_required
from swarm_parallax.experiment import analytic
from swarm_parallax.sources import P1Source
FRR = 2.0 ** -9
rows = [("turn5", 0.05, ["5.4/7.0", "9.1/12.3", "14.2/15.0"]), ("turn5", 0.005, ["27.3/42.9", "59.0/74.8", "74.1/>100"]),
        ("turn10", 0.005, ["67.4/78.9", ">100/>100", ">100/>100"])]
out = []
for man, sv, paper in rows:
    for K, pp in zip((10, 30, 60), paper):
        r = dict(manoeuvre=man, sigma_v=sv, K=K, paper=pp)
        for epoch in ("03:00", "15:00"):
            g = Geometry(scenario("gps8", epoch, man, sigma_v=sv, K=K))
            det = Detector(g, moving_ref=True)
            a = analytic(det, g, P1Source(g, 5e3))
            lr, lrc = lambda_required(det.dof, 0.5, FRR, 2), lambda_required(det.dof_c, 0.5, FRR, 2)
            r[epoch] = dict(lam=a["lam"], lam_c=a["lam_c"], dstar_km=5.0 * max(np.sqrt(a["lam"] / lr), np.sqrt(a["lam_c"] / lrc)))
        out.append(r)
        print(f"{man:6s} σv {sv:<5} {K:2d}s: d* {r['03:00']['dstar_km']:6.1f}/{r['15:00']['dstar_km']:6.1f} km   paper {pp}")
save_json("m3_dstar_movingref", out)
