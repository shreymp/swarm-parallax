"""Swarm parallax test (paper Sec. 5, Algorithm 1).

Residual construction. With whitened misfits
    y = [ (rho - |s - xhat|)/sigma_rho ;  0 (3N prior rows) ;  (rhodot - ehat.sdot)/sigma_v ]
and a whitened nuisance design A (per-epoch satellite delay/frequency offsets, per-epoch receiver
clock/drift per GNSS system, per-epoch drone velocity, per-drone tracking lag, per-drone constant
shape error with ridge prior rows I/sigma_X), the residual is r = (I - U U^T) y with U an orthonormal
basis of A. Under H0 the stacked noise [eps/sigma_rho; -X/sigma_X; epsdot/sigma_v] is white with unit
variance, so r is a projection of white noise.

Score. Q is an orthonormal basis of the Jacobian of r with respect to the 8M source parameters
(ParamSource), synthesized from the ephemeris and the planned trajectory, forward differences.
T = |Q^T r|^2 ~ chi2(rank Q) under H0; Tc uses the pseudorange part only. Combined test: alarm if
T > chi2_{rank Q}(FRR/2) or Tc > chi2_{rank Qc}(FRR/2).
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy import stats

from .measurements import noise_free
from .scenario import Geometry
from .sources import ParamSource, SatelliteSource

FRR_DEFAULT = 2.0 ** -9

# forward-difference steps for (alpha0, beta0, alpha1, beta1, alpha2, beta2, dkappa0, dkappa1)
STEPS = np.array([1e-5, 1e-5, 1e-5, 1e-5, 1e-6, 1e-6, 1e-5, 1e-6])


@dataclass(frozen=True)
class NuisanceConfig:
    sat_delay: bool = True
    rx_clock: bool = True
    shape: bool = True
    sat_freq: bool = True
    rx_drift: bool = True
    velocity: bool = True
    lag: bool = True
    doppler: bool = True


@dataclass
class DefenderView:
    """Geometry the defender uses to form one window's residual."""
    xhat: np.ndarray     # (K, N, 3) UWB shape placed at the GNSS-fix centroid
    s: np.ndarray        # (K, M, 3) ephemeris positions
    sdot: np.ndarray     # (K, M, 3)
    z: np.ndarray        # (K, N, M) LOS acceleration from ephemeris and planned trajectory
    R: np.ndarray        # (K, 3, 3) body-to-ENU rotation (formation attitude)

    @property
    def e(self):
        w = self.s[:, None, :, :] - self.xhat[:, :, None, :]
        return w / np.linalg.norm(w, axis=-1, keepdims=True)


def defender_view(geom: Geometry, centroid=None, q_uwb=None, z=None) -> DefenderView:
    tau = geom.sc.tau
    R = geom.rot(tau)
    c = geom.centre(tau) if centroid is None else np.asarray(centroid)
    q = geom.q_body if q_uwb is None else np.asarray(q_uwb)
    xhat = c[:, None, :] + np.einsum("kab,nb->kna", R, q)
    if z is None:
        z = noise_free(geom, SatelliteSource(geom)).z
    return DefenderView(xhat, geom.sat_pos(tau), geom.sat_vel(tau), z, R)


def _orth(A, rtol=1e-10):
    """Orthonormal basis of range(A) by SVD (returns singular values for diagnostics)."""
    if A.shape[1] == 0:
        return np.zeros((A.shape[0], 0)), np.zeros(0)
    U, s, _ = np.linalg.svd(A, full_matrices=False)
    r = int(np.sum(s > s[0] * rtol))
    return U[:, :r], s


def _orth_qr(A, rtol=1e-10):
    """Orthonormal basis of range(A) by pivoted QR (robust and fast for the large, sparse-ish nuisance
    designs; LAPACK's divide-and-conquer SVD can fail to converge on them). Returns |diag R|."""
    from scipy.linalg import qr
    if A.shape[1] == 0:
        return np.zeros((A.shape[0], 0)), np.zeros(0)
    Q, R, _ = qr(A, mode="economic", pivoting=True)
    d = np.abs(np.diag(R))
    r = int(np.sum(d > d[0] * rtol))
    return Q[:, :r], d


class Detector:
    def __init__(self, geom: Geometry, cfg: NuisanceConfig = NuisanceConfig(), view: DefenderView | None = None,
                 frr: float = FRR_DEFAULT, basis: bool = True, steps=STEPS, moving_ref: bool = False,
                 tau_c: float = 0.0):
        """tau_c > 0: the defender assumes first-order Gauss-Markov noise of that correlation time on
        every pseudorange and range-rate series and runs the test in generalised-least-squares form:
        each series is filtered along time by W = chol(Sigma)^-1 (Sigma_kl = exp(-|k-l| dt / tau_c)),
        and the misfit, the nuisance design and the H1 Jacobian are all built in those coordinates,
        so the statistic is again chi-square under H0 when tau_c is right (paper Sec. 5.4)."""
        self.geom, self.cfg, self.frr = geom, cfg, frr
        self.tau_c = float(tau_c)
        self.W = time_whitener(geom.sc.K, geom.sc.dt, self.tau_c)
        self.moving_ref = moving_ref
        sc = geom.sc
        self.K, self.N, self.M, self.S = sc.K, geom.N, geom.M, geom.S
        self.sr, self.sv, self.sX = sc.sigma_rho, sc.sigma_v, sc.sigma_X
        self.n_obs = self.K * self.N * self.M
        self.n_prior = 3 * self.N if cfg.shape else 0
        self.n_c = self.n_obs + self.n_prior               # pseudorange + prior rows
        self.n_v = self.n_obs if cfg.doppler else 0
        self.L = self.n_c + self.n_v
        self.view0 = view or defender_view(geom)
        self.set_projector(self.view0)
        self.steps = np.asarray(steps, float)
        if basis:
            self.build_basis()

    # ---------------- nuisance projection ----------------
    def _design(self, view: DefenderView):
        K, N, M, S = self.K, self.N, self.M, self.S
        cfg = self.cfg
        sys_idx = self.geom.sys_idx
        idx = np.arange(self.n_obs).reshape(K, N, M)
        e = view.e
        cols_c, cols_v = [], []

        def col(n_rows):
            return np.zeros(n_rows)

        # pseudorange block (+ prior rows)
        nrc = self.n_c
        if cfg.sat_delay:
            for k in range(K):
                for j in range(M):
                    c = col(nrc); c[idx[k, :, j]] = 1.0 / self.sr; cols_c.append(c)
        if cfg.rx_clock:
            for k in range(K):
                for i in range(N):
                    for s_ in range(S):
                        c = col(nrc); c[idx[k, i, sys_idx == s_]] = 1.0 / self.sr; cols_c.append(c)
        if cfg.shape:
            for i in range(N):
                for a in range(3):
                    c = col(nrc)
                    # d(misfit)/dX: e_kij . (R_k[:, a]); X in body axes, constant over the window
                    c[idx[:, i, :].ravel()] = (np.einsum("kma,ka->km", e[:, i], view.R[:, :, a]) / self.sr).ravel()
                    c[self.n_obs + 3 * i + a] = 1.0 / self.sX
                    cols_c.append(c)
        Ac = np.array(cols_c).T if cols_c else np.zeros((nrc, 0))

        Av = np.zeros((self.n_v, 0))
        if cfg.doppler:
            nrv = self.n_v
            if cfg.sat_freq:
                for k in range(K):
                    for j in range(M):
                        c = col(nrv); c[idx[k, :, j]] = 1.0 / self.sv; cols_v.append(c)
            if cfg.rx_drift:
                for k in range(K):
                    for i in range(N):
                        for s_ in range(S):
                            c = col(nrv); c[idx[k, i, sys_idx == s_]] = 1.0 / self.sv; cols_v.append(c)
            if cfg.velocity:
                for k in range(K):
                    for i in range(N):
                        for a in range(3):
                            c = col(nrv); c[idx[k, i, :]] = -e[k, i, :, a] / self.sv; cols_v.append(c)
            if cfg.lag:
                for i in range(N):
                    c = col(nrv); c[idx[:, i, :].ravel()] = view.z[:, i, :].ravel() / self.sv; cols_v.append(c)
            Av = np.array(cols_v).T if cols_v else np.zeros((nrv, 0))
        return Ac, Av

    def _tfilter(self, X: np.ndarray) -> np.ndarray:
        """Apply the time whitener to an observation block (..., n_obs) laid out as (K, N, M)."""
        if self.W is None:
            return X
        lead = X.shape[:-1]
        Xr = X.reshape(*lead, self.K, self.N * self.M)
        return np.einsum("kl,...lp->...kp", self.W, Xr).reshape(*lead, self.n_obs)

    def filter_time(self, Y: np.ndarray) -> np.ndarray:
        """Time-whiten the observation blocks of misfit vector(s) Y (..., L); prior rows untouched."""
        if self.W is None:
            return Y
        Y = np.array(Y, copy=True)
        Y[..., : self.n_obs] = self._tfilter(Y[..., : self.n_obs])
        if self.cfg.doppler:
            Y[..., self.n_c:] = self._tfilter(Y[..., self.n_c:])
        return Y

    def set_projector(self, view: DefenderView):
        Ac, Av = self._design(view)
        if self.W is not None:
            Ac = Ac.copy()
            Ac[: self.n_obs] = self._tfilter(Ac[: self.n_obs].T).T
            if Av.shape[1]:
                Av = self._tfilter(Av.T).T
        self.Uc, self.sc_sing = _orth_qr(Ac)
        self.Uv, self.sv_sing = _orth_qr(Av)
        self.view = view

    def whiten(self, rho, rhodot, view: DefenderView | None = None) -> np.ndarray:
        """Misfit vector(s) y. rho, rhodot: (..., K, N, M). Returns (..., L)."""
        view = view or self.view
        lead = rho.shape[:-3]
        pr = np.linalg.norm(view.s[:, None, :, :] - view.xhat[:, :, None, :], axis=-1)
        m = ((rho - pr) / self.sr).reshape(*lead, self.n_obs)
        parts = [m, np.zeros((*lead, self.n_prior))]
        if self.cfg.doppler:
            pv = np.einsum("knma,kma->knm", view.e, view.sdot)
            parts.append(((rhodot - pv) / self.sv).reshape(*lead, self.n_obs))
        return self.filter_time(np.concatenate(parts, axis=-1))

    def project(self, Y: np.ndarray) -> np.ndarray:
        Y = np.asarray(Y)
        out = np.empty_like(Y)
        yc = Y[..., : self.n_c]
        out[..., : self.n_c] = yc - (yc @ self.Uc) @ self.Uc.T
        if self.cfg.doppler:
            yv = Y[..., self.n_c:]
            out[..., self.n_c:] = yv - (yv @ self.Uv) @ self.Uv.T
        return out

    def residual(self, rho, rhodot, view: DefenderView | None = None) -> np.ndarray:
        return self.project(self.whiten(rho, rhodot, view))

    # ---------------- H1 basis ----------------
    def _synth_residual(self, src):
        nf = noise_free(self.geom, src)
        return self.residual(nf.rho, nf.rhodot, self.view0)

    def build_basis(self):
        geom = self.geom
        base_src = ParamSource(geom, moving_ref=self.moving_ref)
        r0 = self._synth_residual(base_src)
        P = ParamSource.NPAR
        if not self.cfg.doppler:
            pass
        J = np.zeros((self.L, self.M * P))
        for j in range(self.M):
            for p in range(P):
                th = np.zeros((self.M, P))
                th[j, p] = self.steps[p]
                J[:, j * P + p] = (self._synth_residual(base_src.with_theta(th)) - r0) / self.steps[p]
        self.J = J
        self.r0_norm = float(np.linalg.norm(r0))
        self.Q, self.J_sing = _orth(J, rtol=1e-7)
        self.Qc, self.Jc_sing = _orth(J[: self.n_c], rtol=1e-7)
        self.dof, self.dof_c = self.Q.shape[1], self.Qc.shape[1]
        self.thr = stats.chi2.isf(self.frr / 2, self.dof)
        self.thr_c = stats.chi2.isf(self.frr / 2, self.dof_c)

    # ---------------- scores ----------------
    def scores(self, R: np.ndarray):
        """T (joint) and Tc (pseudorange-only) for residual(s) R (..., L)."""
        T = np.sum((R @ self.Q) ** 2, axis=-1)
        Tc = np.sum((R[..., : self.n_c] @ self.Qc) ** 2, axis=-1)
        return T, Tc

    def alarm(self, R: np.ndarray):
        T, Tc = self.scores(R)
        return (T > self.thr) | (Tc > self.thr_c)

    def noncentrality(self, r_signal: np.ndarray):
        """(lambda_joint, lambda_pseudorange) for a noise-free residual."""
        return self.scores(r_signal)

    def pd(self, lam, lam_c):
        """Analytic detection probabilities: joint, pseudorange-only, and the paper's combined lower
        bound max(P_D joint, P_D pseudorange)."""
        pj = stats.ncx2.sf(self.thr, self.dof, lam)
        pc = stats.ncx2.sf(self.thr_c, self.dof_c, lam_c)
        return pj, pc, np.maximum(pj, pc)


def gauss_markov_corr(K: int, dt: float, tau_c: float) -> np.ndarray:
    k = np.arange(K)
    return np.exp(-np.abs(k[:, None] - k[None, :]) * dt / tau_c)


def time_whitener(K: int, dt: float, tau_c: float):
    """W with W Sigma W^T = I for unit-variance first-order Gauss-Markov samples; None if white."""
    if tau_c <= 0:
        return None
    return np.linalg.inv(np.linalg.cholesky(gauss_markov_corr(K, dt, tau_c)))


def lambda_required(dof: int, pd: float = 0.5, frr: float = FRR_DEFAULT, split: int = 2) -> float:
    """Noncentrality for a target P_D at a chi2(dof) test with threshold at FRR/split."""
    from scipy.optimize import brentq
    thr = stats.chi2.isf(frr / split, dof)
    return brentq(lambda lam: stats.ncx2.sf(thr, dof, lam) - pd, 1e-6, 1e6)


def with_view(det: Detector, view: DefenderView) -> Detector:
    """Shallow copy of a detector with the nuisance projector rebuilt for another defender view
    (e.g. the attacked window, whose fix centroid is shifted). The H1 basis is kept."""
    import copy
    new = copy.copy(det)
    new.set_projector(view)
    return new
