"""Monte Carlo windows: the swarm test and the baselines on the same noisy data.

Per trial: white pseudorange and range-rate noise, random receiver clocks and drifts (large, to
exercise the projections), small per-satellite offsets, tracking lags tau_i ~ U(0, lag_max), and a
constant per-drone UWB shape error X ~ N(0, sigma_X^2) in body axes.

The defender's positions are the (erroneous) UWB shape placed at the fix centroid of the
noise-free window. Noise moves the centroid by ~0.1 m, which only changes common-mode terms that
the per-satellite delays absorb; tests/test_mc.py checks this against per-trial noisy fixes.

Baselines (paper Sec. 6, "Baselines"):
  B1  largest |pairwise fix distance - UWB distance| over the window (per measurement)
  B1w same after a moving average over the window's samples (10 samples)
  B1c two-sided CUSUM, drift 0.5, on the normalized pairwise deviation
  B2  per-drone RAIM: largest least-squares residual sum of squares / sigma_rho^2 (per epoch)
  B2w per-drone RAIM accumulated over the window's epochs (largest drone)
Their thresholds are empirical quantiles of legitimate windows (no closed-form null).
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from .detector import Detector, DefenderView, with_view
from .experiment import fixes_noise_free
from .measurements import noise_free
from .positioning import linear_fix_operator
from .scenario import Geometry
from .sources import Source


@dataclass
class TrialSet:
    T: np.ndarray
    Tc: np.ndarray
    alarm: np.ndarray
    base: dict = field(default_factory=dict)   # baseline statistics, name -> (n,)


def _pairs(N):
    iu = np.triu_indices(N, 1)
    return iu[0], iu[1]


class Simulator:
    def __init__(self, geom: Geometry, det: Detector, src: Source, baselines: bool = True,
                 sat_offsets: bool = False, tau_c: float = 0.0):
        """tau_c > 0: the true pseudorange and range-rate noise is first-order Gauss-Markov with that
        correlation time (stationary, same marginal sigma). The detector may assume another tau_c."""
        self.geom, self.det, self.src = geom, det, src
        self.tau_c = float(tau_c)
        # sat_offsets: add random per-epoch satellite delays/frequency offsets (the swarm test
        # projects them out exactly; legitimate broadcast clocks are corrected, so off by default)
        self.sat_offsets = sat_offsets
        sc = geom.sc
        self.nf = noise_free(geom, src)
        # defender view from noise-free fixes (guess near L for an attack, near truth otherwise)
        self.fix_nf, self.res_nf = fixes_noise_free(geom, self.nf, guess_offset=self._guess())
        from .detector import defender_view
        self.view = defender_view(geom, centroid=self.fix_nf.mean(axis=1), z=det.view0.z)
        self.d2 = with_view(det, self.view)
        self.s = geom.sat_pos(sc.tau)
        self.sdot = geom.sat_vel(sc.tau)
        self.baselines = baselines
        if baselines:
            self._prep_baselines()

    def _guess(self):
        D = getattr(self.src, "D", None)
        return np.zeros(3) if D is None else np.asarray(D, float)

    # ---------------- baselines prep ----------------
    def _prep_baselines(self):
        g = self.geom
        self.Hpos, self.Pres = linear_fix_operator(self.s, self.fix_nf, g.sys_idx, g.S)
        self.pi, self.pj = _pairs(g.N)
        dvec = self.fix_nf[:, self.pi] - self.fix_nf[:, self.pj]               # (K, P, 3)
        self.dist_nf = np.linalg.norm(dvec, axis=-1)
        self.u = dvec / self.dist_nf[..., None]
        # predicted std of each pairwise deviation under H0 (for B1c normalization)
        sr, sX = g.sc.sigma_rho, g.sc.sigma_X
        Hi = np.einsum("kpa,kpam->kpm", self.u, self.Hpos[:, self.pi])
        Hj = np.einsum("kpa,kpam->kpm", self.u, self.Hpos[:, self.pj])
        var_fix = sr ** 2 * (np.sum(Hi ** 2, -1) + np.sum(Hj ** 2, -1))
        self.sig_pair = np.sqrt(var_fix + 2 * sX ** 2)                          # (K, P)
        qd = g.q_body[self.pi] - g.q_body[self.pj]
        self.d_uwb_true = np.linalg.norm(qd, axis=-1)

    # ---------------- one batch ----------------
    def run(self, n: int, rng: np.random.Generator, chunk: int = 1000, noisy_fixes: bool = False) -> TrialSet:
        outs = [self._chunk(min(chunk, n - k), rng, noisy_fixes) for k in range(0, n, chunk)]
        T = np.concatenate([o.T for o in outs])
        Tc = np.concatenate([o.Tc for o in outs])
        al = np.concatenate([o.alarm for o in outs])
        base = {k: np.concatenate([o.base[k] for o in outs]) for k in outs[0].base}
        return TrialSet(T, Tc, al, base)

    def _noise(self, rng, shape):
        w = rng.standard_normal(shape)
        if self.tau_c <= 0:
            return w
        phi = np.exp(-self.geom.sc.dt / self.tau_c)
        out = np.empty_like(w)
        out[:, 0] = w[:, 0]
        a = np.sqrt(1 - phi ** 2)
        for k in range(1, shape[1]):
            out[:, k] = phi * out[:, k - 1] + a * w[:, k]
        return out

    def run_with_noise(self, noise: dict, rng: np.random.Generator) -> TrialSet:
        """Score windows whose white noise, lags and shape errors are given (eps, epsd: (n, K, N, M);
        lag: (n, N); X: (n, N, 3)), e.g. slices of one continuous stream shared by overlapping
        sliding windows. Clocks are still drawn here (they are projected out exactly)."""
        return self._chunk(noise["eps"].shape[0], rng, noise=noise)

    def _chunk(self, n, rng, noisy_fixes=False, noise=None) -> TrialSet:
        g, d2, nf, view = self.geom, self.d2, self.nf, self.view
        sc = g.sc
        K, N, M, S = sc.K, g.N, g.M, g.S
        sr, sv, sX = sc.sigma_rho, sc.sigma_v, sc.sigma_X
        eps = self._noise(rng, (n, K, N, M)) * sr
        epsd = self._noise(rng, (n, K, N, M)) * sv
        b = rng.uniform(-3e5, 3e5, (n, K, N, S))
        bd = rng.uniform(-300, 300, (n, K, N, S))
        so = 1.0 if self.sat_offsets else 0.0
        dl = so * rng.uniform(-3e3, 3e3, (n, K, M))
        f = so * rng.uniform(-30.0, 30.0, (n, K, M))
        lag = rng.uniform(0, sc.lag_max, (n, N))
        X = rng.standard_normal((n, N, 3)) * sX
        if noise is not None:
            eps, epsd, lag, X = noise["eps"], noise["epsd"], noise["lag"], noise["X"]
        rho = nf.rho + b[..., g.sys_idx] + dl[:, :, None, :] + eps
        rhodot = nf.rhodot + bd[..., g.sys_idx] + f[:, :, None, :] + lag[:, None, :, None] * nf.z + epsd
        # defender positions: erroneous UWB shape at the noise-free fix centroid
        RX = np.einsum("kab,inb->ikna", view.R, X)
        xhat = view.xhat[None] + RX
        if noisy_fixes:  # full pipeline: centroid of each trial's own noisy fixes
            from .positioning import solve_fixes
            fx, _, _ = solve_fixes(rho, self.s, np.broadcast_to(self.fix_nf, (n, K, N, 3)), g.sys_idx, S)
            xhat = xhat + (fx.mean(axis=2) - self.fix_nf.mean(axis=1)[None])[:, :, None, :]
        w = self.s[None, :, None, :, :] - xhat[:, :, :, None, :]
        rng_ = np.linalg.norm(w, axis=-1)
        m = (rho - rng_) / sr
        parts = [m.reshape(n, -1), np.zeros((n, d2.n_prior))]
        if d2.cfg.doppler:
            e = w / rng_[..., None]
            pv = np.einsum("iknma,kma->iknm", e, self.sdot)
            parts.append(((rhodot - pv) / sv).reshape(n, -1))
        Y = d2.filter_time(np.concatenate(parts, axis=1))
        R = d2.project(Y)
        T, Tc = d2.scores(R)
        al = (T > d2.thr) | (Tc > d2.thr_c)
        base = self._baselines(eps + dl[:, :, None, :], X) if self.baselines else {}
        return TrialSet(T, Tc, al, base)

    # ---------------- baselines ----------------
    def _baselines(self, err, X) -> dict:
        """err: per-measurement pseudorange error that the fixes see (noise + satellite offsets);
        receiver clocks are absorbed exactly by each fix's clock unknowns."""
        g = self.geom
        fix = self.fix_nf[None] + np.einsum("knam,iknm->ikna", self.Hpos, err)      # (n, K, N, 3)
        dv = fix[:, :, self.pi] - fix[:, :, self.pj]
        dist = np.linalg.norm(dv, axis=-1)                                           # (n, K, P)
        qd = (g.q_body[self.pi] + X[:, self.pi]) - (g.q_body[self.pj] + X[:, self.pj])
        d_uwb = np.linalg.norm(qd, axis=-1)                                          # (n, P)
        dev = dist - d_uwb[:, None, :]
        B1 = np.max(np.abs(dev), axis=(1, 2))
        B1w = np.max(np.abs(dev.mean(axis=1)), axis=1)
        z = dev / self.sig_pair[None]
        Sp = np.zeros((z.shape[0], z.shape[2]))
        Sm = np.zeros_like(Sp)
        cmax = np.zeros_like(Sp)
        for k in range(z.shape[1]):
            Sp = np.maximum(0.0, Sp + z[:, k] - 0.5)
            Sm = np.maximum(0.0, Sm - z[:, k] - 0.5)
            cmax = np.maximum(cmax, np.maximum(Sp, Sm))
        B1c = cmax.max(axis=1)
        res = self.res_nf[None] + err
        rr = np.einsum("knml,iknl->iknm", self.Pres, res)
        sse = np.sum(rr ** 2, axis=-1) / g.sc.sigma_rho ** 2                        # (n, K, N)
        B2 = np.max(sse, axis=(1, 2))           # per epoch and drone, largest over the window
        B2w = np.max(sse.sum(axis=1), axis=1)   # accumulated over the window per drone, largest drone
        return dict(B1=B1, B1w=B1w, B1c=B1c, B2=B2, B2w=B2w)


def empirical_thresholds(null: TrialSet, frr: float) -> dict:
    """Thresholds at which a fraction frr of legitimate windows alarm."""
    return {k: float(np.quantile(v, 1.0 - frr)) for k, v in null.base.items()}


def detection_rates(trials: TrialSet, thresholds: dict) -> dict:
    out = {"ours": float(np.mean(trials.alarm))}
    for k, thr in thresholds.items():
        out[k] = float(np.mean(trials.base[k] > thr))
    return out
