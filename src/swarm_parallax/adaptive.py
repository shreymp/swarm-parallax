"""P1-adaptive: an attacker who knows the detector (paper Sec. 7.6, "Adaptive placement").

At fixed d the attacker chooses, for every transmitter, a direction offset (two angles, within
+-0.2 rad of the GNSS-WASP direction) and a constant extra velocity (+-20 m/s), plus the offset of
the reference point R from the swarm centre (+-200 m per axis). The spoof stays exact at R
(P1Source computes the delays that way), so the attacker's capture is unchanged.

Read literally, "d" is measured from R, so a reference offset lets the transmitters sit up to
d + 350 m from the swarm, which is just a larger d. range_from_centre=True closes that: every
transmitter stays at d from the swarm centre (at mid-window, before extra velocity).

Objective (pre-registered): lam / lam_req + lam_c / lam_req_c, i.e. both tests' noncentralities,
each normalised by what it needs for P_D = 0.5 at FRR/2. It is a sum of squares of the stacked
vector w = [Q^T r / sqrt(lam_req); Qc^T r_c / sqrt(lam_req_c)], so the search is bounded nonlinear
least squares (trust-region reflective) with a forward-difference Jacobian, from the GNSS-WASP
placement and from random starts in the box. linear_step() gives the box minimum of the model
linearised at GNSS-WASP (a convex problem) as a check on how nonlinear the objective is.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy.optimize import least_squares, lsq_linear

from .detector import Detector, lambda_required
from .experiment import signal_residual
from .scenario import Geometry
from .sources import P1Source

DIR_BOUND, VEL_BOUND, REF_BOUND = 0.2, 20.0, 200.0
DIR_STEP, VEL_STEP, REF_STEP = 1e-4, 1e-2, 1e-1


def layout(M: int):
    """Bounds and finite-difference steps of the parameter vector [dir (M,2), vel (M,3), ref (3)]."""
    bound = np.concatenate([np.full(2 * M, DIR_BOUND), np.full(3 * M, VEL_BOUND), np.full(3, REF_BOUND)])
    step = np.concatenate([np.full(2 * M, DIR_STEP), np.full(3 * M, VEL_STEP), np.full(3, REF_STEP)])
    return bound, step


def unpack(x, M):
    return dict(extra_dir=x[: 2 * M].reshape(M, 2), extra_vel=x[2 * M: 5 * M].reshape(M, 3),
                ref_offset=x[5 * M:])


@dataclass
class Result:
    x: np.ndarray
    f: float
    lam: float
    lam_c: float
    f_lin: float                       # objective predicted by the last linear model at x
    iters: int
    history: list = field(default_factory=list)


class Attacker:
    def __init__(self, geom: Geometry, det: Detector, d: float = 5000.0, scale=(1.0, 1.0),
                 range_from_centre: bool = False):
        self.geom, self.det, self.d = geom, det, float(d)
        self.range_from_centre = range_from_centre
        self.M = geom.M
        self.bound, self.step = layout(self.M)
        sj = scale[0] * np.sqrt(lambda_required(det.dof, 0.5, det.frr, 2))
        sc = scale[1] * np.sqrt(lambda_required(det.dof_c, 0.5, det.frr, 2))
        self.norm = (sj, sc)
        self.n_evals = 0

    def source(self, x):
        return P1Source(self.geom, self.d, range_from_centre=self.range_from_centre, **unpack(x, self.M))

    def lams(self, x):
        r = signal_residual(self.det, self.geom, self.source(x))[0]
        lam, lam_c = self.det.scores(r)
        return float(lam), float(lam_c)

    def w(self, x):
        self.n_evals += 1
        r = signal_residual(self.det, self.geom, self.source(x))[0]
        a = (r @ self.det.Q) / self.norm[0]
        b = (r[: self.det.n_c] @ self.det.Qc) / self.norm[1]
        return np.concatenate([a, b])

    def jacobian(self, x, w0=None, step_scale=1.0):
        w0 = self.w(x) if w0 is None else w0
        J = np.empty((len(w0), len(x)))
        for k in range(len(x)):
            h = self.step[k] * step_scale
            # step inward at the box edge
            h = -h if x[k] + h > self.bound[k] else h
            xp = x.copy()
            xp[k] += h
            J[:, k] = (self.w(xp) - w0) / h
        return J

    def linear_step(self, x=None):
        """One Gauss-Newton step from x (default: GNSS-WASP): the box minimum of the linear model
        (bounded least squares, convex) and the true objective there. Diagnostic of nonlinearity."""
        x = np.zeros(len(self.bound)) if x is None else x
        w0 = self.w(x)
        J = self.jacobian(x, w0)
        dx = lsq_linear(J, -w0, bounds=(-self.bound - x, self.bound - x), method="bvls").x
        w1 = self.w(x + dx)
        return dict(f0=float(w0 @ w0), f_pred=float(np.sum((w0 + J @ dx) ** 2)), f_true=float(w1 @ w1))

    def optimise(self, x0=None, max_nfev=60) -> Result:
        """Trust-region reflective least squares (scipy) on w with the finite-difference Jacobian."""
        n = len(self.bound)
        x = np.zeros(n) if x0 is None else np.clip(np.asarray(x0, float), -self.bound, self.bound)
        hist = []

        def fun(xx):
            ww = self.w(xx)
            hist.append(float(ww @ ww))
            return ww

        sol = least_squares(fun, x, jac=lambda xx: self.jacobian(xx), bounds=(-self.bound, self.bound),
                            x_scale=self.bound, method="trf", max_nfev=max_nfev, xtol=1e-8, ftol=1e-6)
        lam, lam_c = self.lams(sol.x)
        return Result(x=sol.x, f=float(2 * sol.cost), lam=lam, lam_c=lam_c, f_lin=float("nan"),
                      iters=int(sol.nfev), history=hist)

    def random_start(self, rng):
        return rng.uniform(-self.bound, self.bound)
