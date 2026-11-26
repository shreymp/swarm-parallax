"""Signal sources: real satellites, GNSS-WASP transmitters (P1), and the other attack classes.

Every source returns, at window-relative times tau, the position P (T, M, 3) and velocity Pdot of the
point that radiates satellite j's signal, plus the delay delta (T, M) and its rate that the source
adds. The receiver then measures  rho = |P - x| + delta  and  rhodot = e.(Pdot - v) + delta_rate
(clocks, lags and noise are added in measurements.py).
"""

from __future__ import annotations

import numpy as np

from .scenario import Geometry

H_NUM = 1e-3  # s, time step for numerical source velocities


def _unit(v):
    return v / np.linalg.norm(v, axis=-1, keepdims=True)


class Source:
    def state(self, tau):
        raise NotImplementedError

    def per_drone(self) -> bool:
        return False


class SatelliteSource(Source):
    """Legitimate signals: the source is the satellite (H0)."""

    def __init__(self, geom: Geometry):
        self.geom = geom

    def state(self, tau):
        tau = np.atleast_1d(tau)
        P, Pd = self.geom.sat_pos(tau), self.geom.sat_vel(tau)
        z = np.zeros(P.shape[:2])
        return P, Pd, z, z


class P1Source(Source):
    """GNSS-WASP: one transmitter per satellite at distance d from reference R, on the line from R to
    s_j - (L - R); delays exact at R so a receiver at R computes L = R + offset.

    mode "A1": R(t) is the true swarm centre and the transmitters fly along (paper default).
    mode "A0": R fixed (GNSS-WASP as published).
    extra_dir (M, 2) rotates each transmitter direction (adaptive attacker), extra_vel (M, 3) adds a
    constant velocity to each transmitter, ref_offset (3,) shifts R from the swarm centre.
    range_from_centre=True keeps every transmitter at distance d from the true swarm centre (before
    extra_vel), so that a reference offset cannot buy range; the delays stay exact at R.
    """

    def __init__(self, geom: Geometry, d: float = 5000.0, offset=(1000.0, 0.0, 0.0), mode: str = "A1",
                 R_fixed=None, extra_dir=None, extra_vel=None, ref_offset=None,
                 range_from_centre: bool = False, offset_rate=None, t_start: float = 0.0):
        self.geom, self.d, self.D, self.mode = geom, float(d), np.asarray(offset, float), mode
        self.R_fixed = None if R_fixed is None else np.asarray(R_fixed, float)
        self.extra_dir = None if extra_dir is None else np.asarray(extra_dir, float)
        self.extra_vel = None if extra_vel is None else np.asarray(extra_vel, float)
        self.ref_offset = np.zeros(3) if ref_offset is None else np.asarray(ref_offset, float)
        self.range_from_centre = range_from_centre
        # slow takeover: offset grows as D + offset_rate * max(tau - t_start, 0)
        self.offset_rate = None if offset_rate is None else np.asarray(offset_rate, float)
        self.t_start = float(t_start)
        self._tmid = 0.5 * (geom.sc.K - 1) * geom.sc.dt

    def reference(self, tau):
        tau = np.atleast_1d(tau)
        if self.mode == "A1":
            return self.geom.centre(tau) + self.ref_offset, self.geom.centre_vel(tau)
        R = self.geom.centre(0.0)[0] if self.R_fixed is None else self.R_fixed
        R = R + self.ref_offset
        return np.broadcast_to(R, (len(tau), 3)).copy(), np.zeros((len(tau), 3))

    def _D(self, tau):
        tau = np.atleast_1d(tau).astype(float)
        D = np.broadcast_to(self.D, (len(tau), 3))
        if self.offset_rate is not None:
            D = D + np.maximum(tau - self.t_start, 0.0)[:, None] * self.offset_rate
        return D

    def _tx(self, tau):
        s = self.geom.sat_pos(tau)
        R, _ = self.reference(tau)
        u = _unit(s - self._D(tau)[:, None, :] - R[:, None, :])
        if self.extra_dir is not None:
            a1 = _unit(np.cross(np.array([0.0, 0.0, 1.0]), u))
            a2 = np.cross(u, a1)
            u = _unit(u + self.extra_dir[None, :, 0:1] * a1 + self.extra_dir[None, :, 1:2] * a2)
        T = R[:, None, :] + self.d * u
        if self.range_from_centre:
            c = self.geom.centre(np.atleast_1d(tau))[:, None, :]
            T = c + self.d * _unit(T - c)
        if self.extra_vel is not None:
            T = T + (np.atleast_1d(tau)[:, None, None] - self._tmid) * self.extra_vel[None]
        return T

    def _delay(self, tau):
        s = self.geom.sat_pos(tau)
        R, _ = self.reference(tau)
        # delay exact at R: |T - R| + delta = |s - (R + D)|. With extra_vel, |T - R| varies in time.
        T = self._tx(tau)
        return np.linalg.norm(s - (R + self._D(tau))[:, None, :], axis=-1) - np.linalg.norm(T - R[:, None, :], axis=-1)

    def state(self, tau):
        tau = np.atleast_1d(tau).astype(float)
        T = self._tx(tau)
        Td = (self._tx(tau + H_NUM) - self._tx(tau - H_NUM)) / (2 * H_NUM)
        dl = self._delay(tau)
        dld = (self._delay(tau + H_NUM) - self._delay(tau - H_NUM)) / (2 * H_NUM)
        return T, Td, dl, dld


class TakeoverSource(Source):
    """Slow takeover (paper Sec. 7.6): legitimate signals before t_start (window-relative), then
    GNSS-WASP transmitters whose offset grows from zero at `rate` (m/s) along `direction`."""

    def __init__(self, geom: Geometry, d: float, t_start: float, rate: float = 1.0,
                 direction=(1.0, 0.0, 0.0), **p1):
        self.geom, self.t_start = geom, float(t_start)
        self.D = np.zeros(3)
        rate_vec = rate * _unit(np.asarray(direction, float))
        self.p1 = P1Source(geom, d, offset=(0.0, 0.0, 0.0), offset_rate=rate_vec, t_start=t_start, **p1)
        self.sat = SatelliteSource(geom)

    def state(self, tau):
        tau = np.atleast_1d(tau).astype(float)
        a, b = self.p1.state(tau), self.sat.state(tau)
        on = tau >= self.t_start
        out = []
        for x1, x0 in zip(a, b):
            sel = on.reshape((-1,) + (1,) * (x1.ndim - 1))
            out.append(np.where(sel, x1, x0))
        return tuple(out)


class P0Source(Source):
    """One transmitter for all satellites at distance d from R (in the direction of the zenith-most
    satellite unless given), delays exact at R."""

    def __init__(self, geom: Geometry, d=5000.0, offset=(1000.0, 0.0, 0.0), direction=None):
        self.geom, self.d, self.D = geom, float(d), np.asarray(offset, float)
        if direction is None:
            el = geom.elevations()
            direction = _unit(geom.sat_pos(0.0)[0, int(np.argmax(el))] - geom.centre(0.0)[0])
        self.u = _unit(np.asarray(direction, float))

    def _parts(self, tau):
        R = self.geom.centre(tau)
        T = R + self.d * self.u
        s = self.geom.sat_pos(tau)
        Tm = np.repeat(T[:, None, :], self.geom.M, axis=1)
        dl = np.linalg.norm(s - (R + self.D)[:, None, :], axis=-1) - self.d
        return Tm, dl

    def state(self, tau):
        tau = np.atleast_1d(tau).astype(float)
        T, dl = self._parts(tau)
        Tp, dlp = self._parts(tau + H_NUM)
        Tm, dlm = self._parts(tau - H_NUM)
        return T, (Tp - Tm) / (2 * H_NUM), dl, (dlp - dlm) / (2 * H_NUM)


class P2Source(Source):
    """Ideal ground-array reproduction (paper Sec. 4.3 and App. "mirror law").

    On the horizontal plane z = z0 (the swarm's mean height) the array reproduces exactly the field
    the satellites produce at x + D. Above the antennas the field is the target field reflected about
    that plane, so a drone at x measures |s - D - mirror(x)|, mirror(p) = (p_e, p_n, 2 z0 - p_u).
    A reflection is an isometry, so this equals |mirror(s - D) - x|: one point source per satellite
    at the reflected, shifted satellite position, with no extra delay. Range rate follows the same
    way with the reflected satellite velocity.
    """

    def __init__(self, geom: Geometry, offset=(1000.0, 0.0, 0.0), z0=None):
        self.geom, self.D = geom, np.asarray(offset, float)
        self.z0 = float(geom.centre(0.0)[0, 2]) if z0 is None else float(z0)
        self.flip = np.array([1.0, 1.0, -1.0])

    def state(self, tau):
        tau = np.atleast_1d(tau)
        P = (self.geom.sat_pos(tau) - self.D) * self.flip
        P[..., 2] += 2 * self.z0
        Pd = self.geom.sat_vel(tau) * self.flip
        z = np.zeros(P.shape[:2])
        return P, Pd, z, z


class P3Source(Source):
    """Exact common shift: every measurement as if the swarm were at x + D (sources at s - D)."""

    def __init__(self, geom: Geometry, offset=(1000.0, 0.0, 0.0)):
        self.geom, self.D = geom, np.asarray(offset, float)

    def state(self, tau):
        tau = np.atleast_1d(tau)
        P = self.geom.sat_pos(tau) - self.D
        z = np.zeros(P.shape[:2])
        return P, self.geom.sat_vel(tau), z, z


class ParamSource(Source):
    """The defender's H1 family for the Jacobian: per satellite 8 parameters
    (alpha0, beta0, alpha1, beta1, alpha2, beta2, dkappa0, dkappa1): direction offset, its rate and
    acceleration (rad, rad/s, rad/s^2 along two axes perpendicular to the line of sight; time measured
    from mid-window), inverse-range offset (1/m) and its rate (1/(m s); time measured from window
    start so that a forward step never makes kappa negative), about a fixed reference point g_ref
    (the planned swarm centre at mid-window). theta = 0 reproduces the satellite.

    Velocities are analytic: P = g_ref + u/kappa, Pdot = udot/kappa - kappadot u / kappa^2.
    """

    NPAR = 8

    def __init__(self, geom: Geometry, theta=None, g_ref=None, moving_ref: bool = False):
        """moving_ref=True references the family to the planned swarm-centre trajectory g(t)
        instead of a fixed point (an extension, not the pre-registered default)."""
        self.geom = geom
        self.moving_ref = moving_ref
        M = geom.M
        self.theta = np.zeros((M, self.NPAR)) if theta is None else np.asarray(theta, float).reshape(M, self.NPAR)
        self.tmid = 0.5 * (geom.sc.K - 1) * geom.sc.dt
        self.g_ref = geom.centre(self.tmid)[0] if g_ref is None else np.asarray(g_ref, float)
        u_mid = _unit(geom.sat_pos(self.tmid)[0] - self.g_ref)
        self.a1 = _unit(np.cross(np.array([0.0, 0.0, 1.0]), u_mid))
        self.a2 = np.cross(u_mid, self.a1)

    def with_theta(self, theta):
        out = ParamSource.__new__(ParamSource)
        out.__dict__.update(self.__dict__)
        out.theta = np.asarray(theta, float).reshape(self.theta.shape)
        return out

    def state(self, tau):
        tau = np.atleast_1d(tau).astype(float)
        s, sd = self.geom.sat_pos(tau), self.geom.sat_vel(tau)
        if self.moving_ref:
            gr = self.geom.centre(tau)[:, None, :]
            gv = self.geom.centre_vel(tau)[:, None, :]
        else:
            gr, gv = self.g_ref, 0.0
        sd = sd - gv                      # satellite velocity relative to the reference point
        w0 = s - gr
        rng = np.linalg.norm(w0, axis=-1)
        u0 = w0 / rng[..., None]
        u0d = (sd - np.sum(sd * u0, -1, keepdims=True) * u0) / rng[..., None]
        th = self.theta
        tt = (tau - self.tmid)[:, None]
        ts = tau[:, None]
        al = th[:, 0] + th[:, 2] * tt + 0.5 * th[:, 4] * tt ** 2
        be = th[:, 1] + th[:, 3] * tt + 0.5 * th[:, 5] * tt ** 2
        ald = th[:, 2] + th[:, 4] * tt
        bed = th[:, 3] + th[:, 5] * tt
        kap = 1.0 / rng + th[:, 6] + th[:, 7] * ts
        kapd = -np.sum(u0 * sd, -1) / rng ** 2 + th[:, 7]
        w = u0 + al[..., None] * self.a1 + be[..., None] * self.a2
        wd = u0d + ald[..., None] * self.a1 + bed[..., None] * self.a2
        wn = np.linalg.norm(w, axis=-1, keepdims=True)
        u = w / wn
        ud = (wd - np.sum(wd * u, -1, keepdims=True) * u) / wn
        P = gr + u / kap[..., None]
        Pd = gv + ud / kap[..., None] - (kapd / kap ** 2)[..., None] * u
        z = np.zeros(P.shape[:2])
        return P, Pd, z, z
