"""M3: nonlinear H1 fit on noise-free attacked windows.

Fits the 8M source parameters of ParamSource by nonlinear least squares to the residual of an
attacked window. Checks the paper's statements that (a) the fit places 5 km transmitters at
4.99-5.01 km, and (b) the linearized test keeps nearly all of the nonlinear test's evidence
(noncentralities within 2%, except straight flight with precise Doppler).
lambda_NL = |r|^2 - min_theta |r - r(theta)|^2 ;  lambda_lin = |Q^T r|^2.
"""

import numpy as np
from scipy.optimize import least_squares

from common import save_json, scenario
from swarm_parallax.detector import STEPS, Detector, NuisanceConfig
from swarm_parallax.experiment import signal_residual
from swarm_parallax.scenario import Geometry
from swarm_parallax.sources import P1Source, ParamSource


def fit(g, det, src, code_only):
    r_data, *_ = signal_residual(det, g, src)
    sel = slice(0, det.n_c) if code_only else slice(None)
    y = r_data[sel]
    base = ParamSource(g)
    M, P = g.M, ParamSource.NPAR
    steps = np.tile(STEPS, M)

    def model(x):
        return det._synth_residual(base.with_theta((x * steps).reshape(M, P)))[sel]

    r_base = model(np.zeros(M * P))

    def fun(x):
        return model(x) - y

    def jac(x, *_):
        f0 = model(x)
        J = np.empty((len(f0), len(x)))
        for k in range(len(x)):
            xk = x.copy()
            xk[k] += 0.1
            J[:, k] = (model(xk) - f0) / 0.1
        return J

    # start from the linearized estimate
    Jl = det.J[sel] * 1.0
    x0 = np.linalg.lstsq(Jl, y - r_base, rcond=None)[0] / steps
    lo = np.full(M * P, -np.inf)
    lo[6::P] = 0.0           # kappa offset >= 0 (source not behind the swarm)
    lo[7::P] = -10.0         # kappa rate bounded so kappa stays positive over the window
    x0 = np.maximum(x0, lo + 1e-9)
    sol = least_squares(fun, x0, jac=jac, bounds=(lo, np.inf), method="trf", xtol=1e-12, ftol=1e-12,
                        gtol=1e-12, max_nfev=200)
    th = (sol.x * steps).reshape(M, P)
    tmid = base.tmid
    kb = 1.0 / np.linalg.norm(g.sat_pos(tmid)[0] - base.g_ref, axis=-1)
    rng_mid = 1.0 / (kb + th[:, 6] + th[:, 7] * tmid)
    lam_nl = float(y @ y - sol.fun @ sol.fun)
    Qs = det.Qc if code_only else det.Q
    lam_lin = float(np.sum((Qs.T @ y) ** 2))
    return dict(range_km=rng_mid / 1e3, lam_nl=lam_nl, lam_lin=lam_lin, rel_diff=lam_lin / lam_nl - 1,
                cost=float(sol.cost), nfev=int(sol.nfev), status=int(sol.status))


def main():
    cases = [("A1 straight, pseudorange only", "straight", 0.05, "A1", True),
             ("A0 straight, joint, σv 0.05", "straight", 0.05, "A0", False),
             ("A1 turn 5°/s, joint, σv 0.05", "turn5", 0.05, "A1", False),
             ("A1 turn 5°/s, joint, σv 0.005", "turn5", 0.005, "A1", False),
             ("A1 straight, joint, σv 0.005", "straight", 0.005, "A1", False)]
    out = []
    for label, man, sv, mode, code in cases:
        for epoch in ("03:00", "15:00"):
            g = Geometry(scenario("gps8", epoch, man, sigma_v=sv))
            det = Detector(g)
            r = fit(g, det, P1Source(g, 5000.0, mode=mode), code)
            r.update(case=label, epoch=epoch)
            out.append(r)
            print(f"{label:32s} {epoch}: fitted ranges {r['range_km'].min():.3f}-{r['range_km'].max():.3f} km;"
                  f" λ_lin {r['lam_lin']:.2f}  λ_NL {r['lam_nl']:.2f}  ({100 * r['rel_diff']:+.1f}%)  status {r['status']}")
    save_json("m3_nonlinear", out)


if __name__ == "__main__":
    main()
