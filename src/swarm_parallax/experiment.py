"""Glue: attacked defender views, noise-free signal residuals and analytic noncentralities."""

from __future__ import annotations

import numpy as np

from .detector import Detector, DefenderView, NuisanceConfig, defender_view, with_view
from .measurements import NoiseFree, noise_free
from .positioning import solve_fixes
from .scenario import Geometry, Scenario
from .sources import P1Source, SatelliteSource, Source


def fixes_noise_free(geom: Geometry, nf: NoiseFree, guess_offset=np.zeros(3)):
    """Each drone's own GNSS fix from noise-free (clock-free) measurements."""
    s = geom.sat_pos(geom.sc.tau)
    x0 = nf.x + guess_offset
    x, clk, res = solve_fixes(nf.rho, s, x0, geom.sys_idx, geom.S)
    return x, res


def view_for(geom: Geometry, nf: NoiseFree, z_def=None, guess_offset=np.zeros(3)) -> DefenderView:
    """Defender view for a window: UWB shape (exact here) at the centroid of the drones' fixes."""
    x, _ = fixes_noise_free(geom, nf, guess_offset)
    return defender_view(geom, centroid=x.mean(axis=1), z=z_def)


def signal_residual(det: Detector, geom: Geometry, src: Source, guess_offset=(1000.0, 0.0, 0.0)):
    nf = noise_free(geom, src)
    view = view_for(geom, nf, z_def=det.view0.z, guess_offset=np.asarray(guess_offset, float))
    d2 = with_view(det, view)
    return d2.residual(nf.rho, nf.rhodot, view), d2, nf, view


def analytic(det: Detector, geom: Geometry, src: Source, **kw):
    r, d2, nf, view = signal_residual(det, geom, src, **kw)
    lam, lam_c = det.scores(r)
    pj, pc, pcomb = det.pd(lam, lam_c)
    return dict(lam=float(lam), lam_c=float(lam_c), pd_joint=float(pj), pd_code=float(pc), pd_comb=float(pcomb))
