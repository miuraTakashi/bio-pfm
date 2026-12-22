"""
Gray–Scott 1D — Nishiura–Ueyama self-replicating pulses.

  u_t = Du u_xx − u v^2 + F (1 − u)
  v_t = Dv v_xx + u v^2 − (F + k) v

Defaults match Ueyama, Hokkaido Math. J. 28, 175 (1999) Fig. 3.1 and
Nishiura–Ueyama, Physica D 130, 73 (1999):

  F = 0.04, k = 0.06075, Du = 2e-5, Dv = 1e-5,
  Neumann, L = 0.5, N = 500.

The longer run (L = 1.6, N = 1500) is Ueyama Fig. 1.1.
"""

from __future__ import annotations

import argparse
import os
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

# Ueyama (1999) / Nishiura–Ueyama (1999)
NISHIURA_F = 0.04
NISHIURA_K = 0.06075
NISHIURA_DU = 2.0e-5
NISHIURA_DV = 1.0e-5
# Fig. 3.1 / KURIMS Fig. 2
NISHIURA_L_SHORT = 0.5
NISHIURA_N_SHORT = 500
# Fig. 1.1
NISHIURA_L_LONG = 1.6
NISHIURA_N_LONG = 1500
NISHIURA_T = 8000.0


def laplacian_neumann(a: np.ndarray) -> np.ndarray:
    """Second-order Neumann Laplacian (ghost = reflection)."""
    out = np.empty_like(a)
    out[1:-1] = a[2:] + a[:-2] - 2.0 * a[1:-1]
    out[0] = 2.0 * (a[1] - a[0])
    out[-1] = 2.0 * (a[-2] - a[-1])
    return out


def laplacian_periodic(a: np.ndarray) -> np.ndarray:
    """Second-order periodic Laplacian."""
    return np.roll(a, 1) + np.roll(a, -1) - 2.0 * a


def homogeneous_p(F: float, k: float) -> tuple[float, float]:
    """Non-trivial homogeneous state (smaller-u branch), if it exists."""
    disc = 1.0 - 4.0 * (F + k) ** 2 / max(F, 1e-16)
    if disc <= 0.0:
        return 1.0, 0.0
    u_p = 0.5 * (1.0 - np.sqrt(disc))
    v_p = F * (1.0 - u_p) / (F + k)
    return float(u_p), float(v_p)


def initial_localized_pulse(x: np.ndarray, *, width: float = 0.02) -> tuple[np.ndarray, np.ndarray]:
    """Single pulse: v high / u low on a physical width, rest (u, v) = (1, 0)."""
    xi = (x - 0.5 * (x[0] + x[-1])) / max(width, 1e-12)
    bump = 1.0 / np.cosh(np.clip(xi, -20.0, 20.0)) ** 2
    u = 1.0 - 0.5 * bump
    v = 0.25 * bump
    return u, v


def initial_field(
    x: np.ndarray,
    *,
    kind: str = "pulse",
    F: float = NISHIURA_F,
    k: float = NISHIURA_K,
    width: float = 0.02,
) -> tuple[np.ndarray, np.ndarray]:
    if kind == "pulse":
        return initial_localized_pulse(x, width=width)
    if kind == "left_front":
        u = np.ones_like(x)
        v = np.zeros_like(x)
        left = x <= x[0] + 0.10 * (x[-1] - x[0])
        u[left] = 0.45
        v[left] = 0.30
        return u, v
    if kind == "near_P":
        u_p, v_p = homogeneous_p(F, k)
        rng = np.random.default_rng(1)
        u = np.full_like(x, u_p) + rng.normal(0.0, 0.02, size=x.size)
        v = np.full_like(x, v_p) + rng.normal(0.0, 0.02, size=x.size)
        xi = (x - 0.5 * (x[0] + x[-1])) / 0.05
        bump = 1.0 / np.cosh(np.clip(xi, -20.0, 20.0)) ** 2
        u = np.clip(u + 0.25 * bump, 0.0, 1.5)
        v = np.maximum(v - 0.15 * bump, 0.0)
        return u, v
    if kind == "n_mode":
        xi = np.linspace(0.0, np.pi, x.size)
        u = 1.0 - 0.22 * (1.0 + np.cos(4.0 * xi))
        v = 0.28 * (1.0 + np.cos(4.0 * xi))
        return u, v
    if kind == "one_mode":
        xi = np.linspace(0.0, np.pi, x.size)
        u = 1.0 - 0.18 * (1.0 + np.cos(xi))
        v = 0.26 * (1.0 + np.cos(xi))
        return u, v
    if kind == "two_pulses":
        return _multi_sech_pulses(x, (0.22, 0.78), width=width)
    if kind == "pulse_left":
        return _multi_sech_pulses(x, (0.28,), width=width)
    if kind == "pulse_offcenter":
        # Ueyama Fig. 5.2(b): a perfectly centered sech stays even and
        # never leaves the two-pulse traveling state. A 4% shift is
        # still a one-pulse trigger (Fig. 5.1) but allows 2→3 splitting.
        return _multi_sech_pulses(x, (0.48,), width=width)
    if kind == "three_pulses":
        return _multi_sech_pulses(x, (0.18, 0.50, 0.82), width=width)
    if kind == "four_pulses":
        return _multi_sech_pulses(x, (0.125, 0.375, 0.625, 0.875), width=width)
    if kind == "uniform_P":
        u_p, v_p = homogeneous_p(F, k)
        rng = np.random.default_rng(1)
        u = np.clip(np.full_like(x, u_p) + rng.normal(0.0, 0.008, size=x.size), 0.0, 1.5)
        v = np.maximum(np.full_like(x, v_p) + rng.normal(0.0, 0.008, size=x.size), 0.0)
        return u, v
    raise ValueError(kind)


def _multi_sech_pulses(
    x: np.ndarray, fractions: tuple[float, ...], *, width: float
) -> tuple[np.ndarray, np.ndarray]:
    u = np.ones_like(x)
    v = np.zeros_like(x)
    x0, x1 = float(x[0]), float(x[-1])
    for frac in fractions:
        xc = x0 + frac * (x1 - x0)
        xi = (x - xc) / max(width, 1e-12)
        bump = 1.0 / np.cosh(np.clip(xi, -20.0, 20.0)) ** 2
        u -= 0.5 * bump
        v += 0.25 * bump
    return np.clip(u, 0.0, 1.5), np.maximum(v, 0.0)


def simulate_gs1d_nishiura(
    *,
    F: float = NISHIURA_F,
    k: float = NISHIURA_K,
    du: float = NISHIURA_DU,
    dv: float = NISHIURA_DV,
    L: float = NISHIURA_L_SHORT,
    n: int = NISHIURA_N_SHORT,
    t_end: float = NISHIURA_T,
    n_kymo: int = 400,
    pulse_width: float = 0.02,
    ic: str = "pulse",
    bc: str = "neumann",
    cfl: float = 0.2,
    u0: np.ndarray | None = None,
    v0: np.ndarray | None = None,
) -> dict:
    """Gray–Scott on [0, L]. Neumann (default) or periodic."""
    n = int(n)
    periodic = bc == "periodic"
    if periodic:
        # x = L is identified with x = 0, so the grid stores n distinct points.
        dx = L / n
        x = np.arange(n, dtype=float) * dx
        lap = laplacian_periodic
    elif bc == "neumann":
        dx = L / (n - 1)
        x = np.linspace(0.0, L, n)
        lap = laplacian_neumann
    else:
        raise ValueError(bc)
    # 1D explicit diffusion is stable for dt D / dx^2 <= 1/2. 0.2 is the
    # default. The traveling breather at D_u=O(1) splits numerically at 0.2
    # and stays a single pulse at 0.12.
    dt = cfl * (dx * dx / max(du, dv))
    n_steps = int(np.ceil(t_end / dt))
    dt = t_end / n_steps
    if u0 is not None and v0 is not None:
        u = np.asarray(u0, dtype=float).copy()
        v = np.asarray(v0, dtype=float).copy()
        if u.shape != (n,) or v.shape != (n,):
            raise ValueError("u0/v0 must match n")
    else:
        u, v = initial_field(x, kind=ic, F=F, k=k, width=pulse_width)
    Fk = F + k
    inv_dx2 = 1.0 / (dx * dx)
    rec = max(1, n_steps // n_kymo)

    kymo: list[np.ndarray] = []
    times: list[float] = []
    for step in range(n_steps + 1):
        if step % rec == 0 or step == n_steps:
            kymo.append(v.copy())
            times.append(step * dt)
            if step == n_steps:
                break
        lap_u = lap(u) * inv_dx2
        lap_v = lap(v) * inv_dx2
        uv2 = u * v * v
        u = u + dt * (du * lap_u - uv2 + F * (1.0 - u))
        v = v + dt * (dv * lap_v + uv2 - Fk * v)
        np.maximum(v, 0.0, out=v)
        np.clip(u, 0.0, 1.5, out=u)

    kymo_arr = np.asarray(kymo)
    return {
        "v": kymo_arr,
        "t": np.asarray(times),
        "x": x,
        "dx": dx,
        "dt": dt,
        "n_steps": n_steps,
        "F": F,
        "k": k,
        "L": L,
        "n": n,
        "t_end": float(times[-1]),
        "u_final": u,
        "v_final": v,
    }


def four_mode_from_srp_neighborhood(
    *,
    k_hold: float = 0.0609,
    noise: float = 0.02,
    seed: int = 1,
    n: int = 400,
    t_prep: float = 8000.0,
    t_hold: float = 6000.0,
) -> dict:
    """Take the static-SRP 4-pulse attractor, add noise, hold on the SN-stable side."""
    prep = simulate_gs1d_nishiura(
        F=NISHIURA_F, k=NISHIURA_K, L=NISHIURA_L_SHORT, n=n, t_end=t_prep, n_kymo=80
    )
    rng = np.random.default_rng(seed)
    u = np.clip(prep["u_final"] + rng.normal(0.0, noise, size=n), 0.0, 1.5)
    v = np.maximum(prep["v_final"] + rng.normal(0.0, noise, size=n), 0.0)
    hold = simulate_gs1d_nishiura(
        F=NISHIURA_F, k=k_hold, L=NISHIURA_L_SHORT, n=n, t_end=t_hold, n_kymo=220, u0=u, v0=v
    )
    hold["label"] = "4-mode near SRP sol. + noise"
    hold["cite"] = "prep k=0.06075 then hold"
    hold["peaks"] = _peak_path(hold["v"])
    return hold


def one_mode_from_branch_neighborhood(
    *,
    F: float = NISHIURA_F,
    L: float = 0.06,
    n: int = 100,
    k_prep: float = 0.0585,
    k_hold: float = 0.0581,
    t_prep: float = 4000.0,
    t_hold: float = 6000.0,
    pulse_width: float = 0.020,
    noise: float = 0.0,
    seed: int = 1,
) -> dict:
    """Ueyama (1999) Fig. 4.9: sit on the 1-mode branch, then step just past its SN.

    Prep at ``k_prep`` (paper: 0.0585) until the profile is a numerical 1-mode
    pulse; then integrate at ``k_hold`` (paper: 0.0581) where that branch has
    already disappeared. The orbit stays near the ruin of the SN, then dies.
    """
    # Localized sech ICs die on the paper interval. Grow the 1-mode from
    # the nontrivial homogeneous state P plus a Neumann cosine (AUTO 1-mode).
    x = np.linspace(0.0, L, n)
    u_p, v_p = homogeneous_p(F, k_prep)
    if u_p >= 0.99:
        raise RuntimeError(f"no nontrivial P at k={k_prep:g}")
    mode = np.cos(np.pi * x / max(L, 1e-12))
    prep = None
    for eps in (0.08, 0.12, 0.16, 0.22):
        u0 = np.clip(u_p + eps * mode, 0.0, 1.5)
        v0 = np.maximum(v_p + eps * mode, 0.0)
        cand = simulate_gs1d_nishiura(
            F=F, k=k_prep, L=L, n=n, t_end=t_prep, n_kymo=50, u0=u0, v0=v0
        )
        span = float(cand["v_final"].max() - cand["v_final"].min())
        if span >= 0.10 and float(cand["v_final"].max()) >= 0.15:
            prep = cand
            break
    if prep is None:
        raise RuntimeError("1-mode did not grow from P + cosine")
    k_prep = float(k_prep)
    rng = np.random.default_rng(seed)
    u = np.clip(prep["u_final"] + rng.normal(0.0, noise, size=n), 0.0, 1.5)
    v = np.maximum(prep["v_final"] + rng.normal(0.0, noise, size=n), 0.0)
    hold = simulate_gs1d_nishiura(
        F=F, k=k_hold, L=L, n=n, t_end=t_hold, n_kymo=280, u0=u, v0=v
    )
    hold["label"] = "Self-destruction (1-mode SN)"
    hold["cite"] = f"Ueyama 1999 Fig. 4.9; prep k={k_prep:g}"
    hold["k_prep"] = k_prep
    hold["v_prep_max"] = float(prep["v_final"].max())
    hold["peaks"] = _peak_path(hold["v"])
    return hold


def annihilation_head_on_collision(
    *,
    F: float = 0.0198,
    k: float = 0.0480,
    du: float = 5.0e-5,
    dv: float = 2.5e-5,
    L: float = 2.0,
    n: int = 401,
    t_prep: float = 1200.0,
    t_hold: float = 2000.0,
    pulse_width: float = 0.04,
) -> dict:
    """Head-on annihilation: Nishiura–Teramoto–Ueda, Phys. Rev. E 67, 056210 (2003).

    At F=0.0198, k < k_c≈0.0497859 a well-settled symmetric pair of traveling
    pulses annihilates (k > k_c: repulsion). Du=5e-5, Dv=2.5e-5, L=2, dx=0.005.
    Symmetric collision is equivalent to a Neumann wall hit.
    """
    # Grow one traveling pulse off-center on a larger interval so it can settle
    # without hitting a wall (paper: "well-settled pair" / long run on a large interval).
    dx_paper = 0.005
    L_prep = 4.0
    n_prep = int(round(L_prep / dx_paper)) + 1
    x_p = np.linspace(0.0, L_prep, n_prep)
    # Off-center seed so the pulse picks a direction; keep it far from both walls
    # for the whole prep window (speed is O(10^{-3})).
    u0, v0 = _multi_sech_pulses(x_p, (0.55,), width=pulse_width)
    prep = simulate_gs1d_nishiura(
        F=F,
        k=k,
        du=du,
        dv=dv,
        L=L_prep,
        n=n_prep,
        t_end=t_prep,
        n_kymo=80,
        u0=u0,
        v0=v0,
    )
    u_s, v_s = prep["u_final"], prep["v_final"]
    if float(np.max(v_s)) < 0.08:
        raise RuntimeError("traveling-pulse prep died before collision")
    i0 = int(np.argmax(prep["v"][max(0, len(prep["v"]) - 8)]))
    i1 = int(np.argmax(v_s))
    xc = float(x_p[i1])
    going_right = float(x_p[i1]) >= float(x_p[i0])
    if xc < 0.35 or xc > L_prep - 0.35:
        raise RuntimeError(f"prep pulse too close to a wall (xc={xc:.3f})")

    x = np.linspace(0.0, L, n)
    x_left, x_right = 0.28 * L, 0.72 * L
    u = np.ones(n)
    v = np.zeros(n)
    # Same orientation keeps the travel direction; a spatial flip reverses it.
    left_flip = not going_right
    for x_put, flip in ((x_left, left_flip), (x_right, not left_flip)):
        src = xc - (x - x_put) if flip else (x - x_put + xc)
        u_p = np.interp(src, x_p, u_s, left=1.0, right=1.0)
        v_p = np.interp(src, x_p, v_s, left=0.0, right=0.0)
        bump = v_p > 0.04
        u = np.where(bump, np.minimum(u, u_p), u)
        v = np.maximum(v, v_p)
    hold = simulate_gs1d_nishiura(
        F=F, k=k, du=du, dv=dv, L=L, n=n, t_end=t_hold, n_kymo=260, u0=u, v0=v
    )
    hold["label"] = "Collision annihilation"
    hold["cite"] = "Nishiura–Teramoto–Ueda PRE 67, 056210 (2003); k<k_c"
    hold["peaks"] = _peak_path(hold["v"])
    return hold


def _yadome_shifted_seed(x: np.ndarray, L: float, *, width: float = 4.0) -> tuple[np.ndarray, np.ndarray]:
    """Asymmetric pulse in Nishiura variables (substrate u, activator v).

    Yadome et al. write the activator as u (rest 0) and the substrate as v (rest 1).
    Here v is that activator and u is that substrate. A spatial shift between the
    two profiles breaks reflection symmetry so the pulse selects one direction
    instead of splitting into a counter-propagating pair.
    """
    xc = 0.35 * L
    xi = (x - xc + 0.5 * L) % L - 0.5 * L
    bump_v = 1.0 / np.cosh(np.clip(xi / width, -20.0, 20.0)) ** 2
    bump_u = 1.0 / np.cosh(np.clip((xi - 0.6 * width) / width, -20.0, 20.0)) ** 2
    u = 1.0 - 0.55 * bump_u
    v = 0.9 * bump_v
    return np.clip(u, 0.0, 1.5), np.maximum(v, 0.0)


def _isolate_activator_pulse(u: np.ndarray, v: np.ndarray, dx: float) -> tuple[np.ndarray, np.ndarray]:
    """Keep the tallest activator peak and its tails; background elsewhere.

    A hard cutoff of the tails nucleates a second pulse, so the window includes
    the region above 5% of the peak plus about 8 length units of the tail.
    """
    n = v.size
    i = int(np.argmax(v))
    if float(v[i]) < 0.05:
        raise RuntimeError("traveling-breather prep died before isolation")
    thr = max(0.02, 0.05 * float(v[i]))
    left = i
    for _ in range(n // 3):
        j = (left - 1) % n
        if v[j] < thr:
            break
        left = j
    right = i
    for _ in range(n // 3):
        j = (right + 1) % n
        if v[j] < thr:
            break
        right = j
    u2 = np.ones(n)
    v2 = np.zeros(n)
    j = left
    for _ in range(n):
        u2[j] = u[j]
        v2[j] = v[j]
        if j == right:
            break
        j = (j + 1) % n
    margin = max(4, int(round(8.0 / dx)))
    for s in range(1, margin):
        for j in ((left - s) % n, (right + s) % n):
            if v[j] > 1.0e-4:
                u2[j] = u[j]
                v2[j] = v[j]
    return u2, v2


def _activator_components(v: np.ndarray, thr: float = 0.08) -> int:
    above = v > thr
    if not np.any(above):
        return 0
    return int(np.sum(above & ~np.roll(above, 1)))


def traveling_breather(
    *,
    F: float = 0.018,
    k: float = 0.052,
    du: float = 4.088,
    dv: float = 1.0,
    L: float = 250.0,
    n: int = 1600,
    t_prep: float = 700.0,
    t_settle: float = 500.0,
    t_hold: float = 1500.0,
    n_kymo: int = 280,
    cfl: float = 0.12,
) -> dict:
    """One traveling breather: Yadome–Ueda–Nagayama, Phys. Rev. E 83, 056207 (2011).

    Their form is activator–substrate with diffusivities (1, d) and rest state
    (u, v) = (0, 1). In this file's Nishiura variables that is Du = d (substrate),
    Dv = 1 (activator), rest (1, 0). At (d, F, k) = (4.088, 0.018, 0.052) the
    width of a single propagating pulse oscillates (their Fig. for the
    width-oscillating pulse). A symmetric seed on a Neumann interval splits
    into two counter-propagating pulses; here the domain is periodic and only
    one pulse is kept.
    """
    x = np.arange(n, dtype=float) * (L / n)
    u0, v0 = _yadome_shifted_seed(x, L)
    prep = simulate_gs1d_nishiura(
        F=F, k=k, du=du, dv=dv, L=L, n=n, t_end=t_prep, n_kymo=30,
        bc="periodic", cfl=cfl, u0=u0, v0=v0,
    )
    u, v = _isolate_activator_pulse(prep["u_final"], prep["v_final"], prep["dx"])
    if _activator_components(v) != 1:
        raise RuntimeError("breather isolation did not leave a single pulse")
    settled = simulate_gs1d_nishiura(
        F=F, k=k, du=du, dv=dv, L=L, n=n, t_end=t_settle, n_kymo=20,
        bc="periodic", cfl=cfl, u0=u, v0=v,
    )
    u, v = settled["u_final"], settled["v_final"]
    hold = simulate_gs1d_nishiura(
        F=F, k=k, du=du, dv=dv, L=L, n=n, t_end=t_hold, n_kymo=n_kymo,
        bc="periodic", cfl=cfl, u0=u, v0=v,
    )
    n_end = _activator_components(hold["v_final"])
    if n_end != 1:
        raise RuntimeError(f"traveling breather ended with {n_end} pulses")
    hold["label"] = "Traveling breather"
    hold["cite"] = "Yadome–Ueda–Nagayama PRE 83, 056207 (2011); d=4.088"
    hold["peaks"] = _peak_path(hold["v"])
    return hold


# Ueyama (1999) Fig. 5.1 / Nishiura–Ueyama (2001) Fig. 6 — 1D の報告レジーム。
# 旧 10 枚の英語名（Soliton, Branching, Mixed mode 等）は Pearson 2D 由来で、
# 西浦・上山の 1D 分類ではない。
NISHIURA_CASES: list[dict] = [
    {
        "label": "Standing pulse (a)",
        "F": 0.04,
        "k": 0.0612,
        "L": 0.5,
        "n": 500,
        "t_end": 8000.0,
        "cite": "Ueyama 1999 Fig. 5.1(a)",
    },
    {
        "label": "Static SRP (c)",
        "F": 0.04,
        "k": 0.06075,
        "L": 0.5,
        "n": 500,
        "t_end": 8000.0,
        "cite": "Ueyama 1999 Fig. 3.1",
    },
    {
        "label": "Faster static SRP",
        "F": 0.04,
        "k": 0.0605,
        "L": 0.5,
        "n": 500,
        "t_end": 8000.0,
        "cite": "Ueyama 1999 Fig. 3.7",
    },
    {
        "label": "SRP, larger domain",
        "F": 0.04,
        "k": 0.06075,
        "L": 0.8,
        "n": 750,
        "t_end": 8000.0,
        "cite": "Ueyama 1999 Fig. 3.9",
    },
    {
        "label": "Traveling pulse (b)",
        "F": 0.025,
        "k": 0.0552,
        "L": 0.5,
        "n": 500,
        "t_end": 8000.0,
        "cite": "Ueyama 1999 Fig. 5.1(b); Nishiura–Ueyama 2001 region 2",
    },
    {
        "label": "Propagating SRP (c)",
        "F": 0.025,
        "k": 0.0542,
        "L": 0.5,
        "n": 500,
        "t_end": 16000.0,
        "ic": "pulse_offcenter",
        "cite": "Ueyama 1999 Fig. 5.2(b)",
    },
    {
        "label": "STC (static type)",
        "F": 0.035,
        "k": 0.05632,
        "L": 0.8,
        "n": 750,
        "t_end": 16000.0,
        "ic": "near_P",
        "cite": "Nishiura–Ueyama 2001",
    },
    {
        "label": "Traveling front (5)",
        "F": 0.035,
        "k": 0.052,
        "L": 0.8,
        "n": 750,
        "t_end": 8000.0,
        "ic": "left_front",
        "cite": "Nishiura–Ueyama 2001 Fig. 6 region 5",
    },
    {
        "label": "Self-destruction",
        "F": 0.04,
        "k": 0.0581,
        "L": 0.06,
        "n": 100,
        "t_end": 6000.0,
        "ic": "one_mode_branch",
        "k_prep": 0.0585,
        "t_prep": 2500.0,
        "cite": "Ueyama 1999 Fig. 4.9–4.11",
    },
    {
        "label": "Decay to (1,0)",
        "F": 0.04,
        "k": 0.065,
        "L": 0.5,
        "n": 500,
        "t_end": 4000.0,
        "cite": "Ueyama 1999 large-k / O1",
    },
]

# 1D で文献にあるパターンの検証セット（西浦・上山 / Doelman–Kaper / Ei ら）。
PATTERN_VERIFY_CASES: list[dict] = [
    {
        "label": "1. Standing pulse",
        "F": 0.04,
        "k": 0.0612,
        "L": 0.5,
        "n": 400,
        "t_end": 8000.0,
    },
    {
        "label": "2. 4-mode Turing",
        "F": 0.04,
        "k": 0.0609,
        "L": 0.5,
        "n": 400,
        "t_end": 6000.0,
        "ic": "srp_4mode_noise",
        "t_prep": 8000.0,
    },
    {
        "label": "3. Decay to (1,0)",
        "F": 0.04,
        "k": 0.065,
        "L": 0.5,
        "n": 400,
        "t_end": 3000.0,
    },
    {
        "label": "4. Homogeneous P",
        "F": 0.035,
        "k": 0.052,
        "L": 0.5,
        "n": 400,
        "t_end": 4000.0,
        "ic": "uniform_P",
    },
    {
        "label": "5. Traveling pulse (b)",
        "F": 0.025,
        "k": 0.0552,
        "L": 0.5,
        "n": 400,
        "t_end": 8000.0,
        "cite": "Ueyama 1999 Fig. 5.1(b); Nishiura–Ueyama 2001 region 2",
    },
    {
        "label": "6. Traveling breather",
        "F": 0.018,
        "k": 0.052,
        "du": 4.088,
        "dv": 1.0,
        "L": 250.0,
        "n": 1600,
        "t_end": 1600.0,
        "t_prep": 700.0,
        "ic": "traveling_breather",
        "note": r"$D_u=4.088$, $D_v=1$",
        "cite": "Yadome–Ueda–Nagayama PRE 83, 056207 (2011); width-oscillating pulse",
    },
    {
        "label": "7. Static SRP (2^n)",
        "F": 0.04,
        "k": 0.06075,
        "L": 0.5,
        "n": 400,
        "t_end": 8000.0,
    },
    {
        # Ueyama Fig. 5.2(b): one-pulse trigger just past the oscillatory SN.
        # Centered (even) sech → two bouncing TPs, no further split.
        # A 4% off-center pulse travels, then 2→3 onto a Turing state.
        "label": "8. Propagating SRP",
        "F": 0.025,
        "k": 0.0542,
        "L": 0.5,
        "n": 500,
        "t_end": 16000.0,
        "ic": "pulse_offcenter",
        "cite": "Ueyama 1999 Fig. 5.2(b)",
    },
    {
        # Ei–Nishiura–Ueda (2001): one pulse on a long interval, 1→2→4→6.
        # After the 4-pulse state only the outer pulses split.
        "label": "9. Edge-splitting",
        "F": 0.04,
        "k": 0.06075,
        "L": 1.6,
        "n": 700,
        "t_end": 14000.0,
        "ic": "pulse",
        "cite": "Ei–Nishiura–Ueda 2001; Ueyama 1999 Fig. 1.1 domain",
    },
    {
        "label": "10. Self-destruction",
        "F": 0.04,
        "k": 0.0581,
        "L": 0.06,
        "n": 80,
        "t_end": 8000.0,
        "ic": "one_mode_branch",
        "k_prep": 0.0585,
        "t_prep": 1500.0,
    },
    {
        "label": "11. Traveling front",
        "F": 0.035,
        "k": 0.052,
        "L": 0.8,
        "n": 500,
        "t_end": 6000.0,
        "ic": "left_front",
    },
    {
        "label": "12. Collision / annihil.",
        "F": 0.0198,
        "k": 0.0480,
        "du": 5.0e-5,
        "dv": 2.5e-5,
        "L": 2.0,
        "n": 401,
        "t_end": 2000.0,
        "t_prep": 1200.0,
        "ic": "annihilation_collision",
        "cite": "Nishiura–Teramoto–Ueda PRE 67, 056210 (2003); k<k_c",
    },
    {
        "label": "13. STC static",
        "F": 0.035,
        "k": 0.05632,
        "L": 0.8,
        "n": 600,
        "t_end": 16000.0,
        "ic": "near_P",
    },
    {
        "label": "14. STC traveling",
        "F": 0.025,
        "k": 0.053,
        "L": 0.8,
        "n": 600,
        "t_end": 16000.0,
        "ic": "near_P",
    },
    {
        "label": "15. STC annihilation",
        "F": 0.030,
        "k": 0.053,
        "L": 0.8,
        "n": 600,
        "t_end": 16000.0,
        "ic": "two_pulses",
    },
]


# 旧アトラス 10 枚。名前は Pearson 2D 風で、西浦の用語ではない。
OLD_ATLAS_SWEEP: list[dict] = [
    {"label": "Soliton", "F": 0.020, "k": 0.048},
    {"label": "Chaotic", "F": 0.022, "k": 0.052},
    {"label": "Expanding", "F": 0.024, "k": 0.054},
    {"label": "Slow replication", "F": 0.026, "k": 0.056},
    {"label": "Traveling waves", "F": 0.030, "k": 0.058},
    {"label": "Stripe formation", "F": 0.034, "k": 0.059},
    {"label": "Branching", "F": 0.038, "k": 0.061},
    {"label": "Pulse splitting", "F": 0.040, "k": 0.060},
    {"label": "Mixed mode", "F": 0.042, "k": 0.063},
    {"label": "Stable stripes", "F": 0.046, "k": 0.063},
]


def _run_case(case: dict) -> dict:
    if str(case.get("ic", "pulse")) == "one_mode_branch":
        r = one_mode_from_branch_neighborhood(
            F=float(case.get("F", NISHIURA_F)),
            L=float(case.get("L", 0.06)),
            n=int(case.get("n", 100)),
            k_prep=float(case.get("k_prep", 0.0585)),
            k_hold=float(case.get("k", 0.0581)),
            t_prep=float(case.get("t_prep", 4000.0)),
            t_hold=float(case.get("t_end", 6000.0)),
            pulse_width=float(case.get("pulse_width", 0.020)),
        )
        r["label"] = case["label"]
        r["cite"] = case.get("cite", r.get("cite", ""))
        r["note"] = case.get("note", "")
        return r
    if str(case.get("ic", "pulse")) == "annihilation_collision":
        r = annihilation_head_on_collision(
            F=float(case.get("F", 0.0198)),
            k=float(case.get("k", 0.0480)),
            du=float(case.get("du", 5.0e-5)),
            dv=float(case.get("dv", 2.5e-5)),
            L=float(case.get("L", 2.0)),
            n=int(case.get("n", 401)),
            t_prep=float(case.get("t_prep", 1200.0)),
            t_hold=float(case.get("t_end", 5000.0)),
            pulse_width=float(case.get("pulse_width", 0.04)),
        )
        r["label"] = case["label"]
        r["cite"] = case.get("cite", r.get("cite", ""))
        r["note"] = case.get("note", "")
        return r
    if str(case.get("ic", "pulse")) == "traveling_breather":
        r = traveling_breather(
            F=float(case.get("F", 0.018)),
            k=float(case.get("k", 0.052)),
            du=float(case.get("du", 4.088)),
            dv=float(case.get("dv", 1.0)),
            L=float(case.get("L", 250.0)),
            n=int(case.get("n", 1600)),
            t_prep=float(case.get("t_prep", 700.0)),
            t_settle=float(case.get("t_settle", 500.0)),
            t_hold=float(case.get("t_end", 1500.0)),
            n_kymo=int(case.get("n_kymo", 280)),
            cfl=float(case.get("cfl", 0.12)),
        )
        r["label"] = case["label"]
        r["cite"] = case.get("cite", r.get("cite", ""))
        r["note"] = case.get("note", "")
        return r
    if str(case.get("ic", "pulse")) == "srp_4mode_noise":
        r = four_mode_from_srp_neighborhood(
            k_hold=float(case.get("k", 0.0609)),
            n=int(case.get("n", 400)),
            t_prep=float(case.get("t_prep", 8000.0)),
            t_hold=float(case.get("t_end", 6000.0)),
            noise=float(case.get("noise", 0.02)),
        )
        r["label"] = case["label"]
        r["cite"] = case.get("cite", r.get("cite", ""))
        return r
    r = simulate_gs1d_nishiura(
        F=float(case["F"]),
        k=float(case["k"]),
        du=float(case.get("du", NISHIURA_DU)),
        dv=float(case.get("dv", NISHIURA_DV)),
        L=float(case.get("L", NISHIURA_L_SHORT)),
        n=int(case.get("n", NISHIURA_N_SHORT)),
        t_end=float(case.get("t_end", NISHIURA_T)),
        n_kymo=int(case.get("n_kymo", 220)),
        pulse_width=float(case.get("pulse_width", 0.02)),
        ic=str(case.get("ic", "pulse")),
    )
    r["label"] = case["label"]
    r["cite"] = case.get("cite", "")
    r["peaks"] = _peak_path(r["v"])
    return r


def _count_peaks(row: np.ndarray, thresh: float = 0.08) -> int:
    above = row > thresh
    left = np.r_[False, row[1:] >= row[:-1]]
    right = np.r_[row[:-1] >= row[1:], False]
    return int(np.sum(above & left & right))


def _peak_path(v: np.ndarray) -> tuple[int, int, int]:
    i0, i1, i2 = 0, len(v) // 2, -1
    return _count_peaks(v[i0]), _count_peaks(v[i1]), _count_peaks(v[i2])


def _save_catalog(results: list[dict], out_path: Path, suptitle: str) -> None:
    out_path.parent.mkdir(parents=True, exist_ok=True)
    n_panel = len(results)
    ncols = 5 if n_panel <= 10 else 5
    if n_panel == 15:
        ncols = 5
    nrows = int(np.ceil(n_panel / ncols))
    fig, axes = plt.subplots(
        nrows, ncols, figsize=(2.35 * ncols, 3.15 * nrows), layout="constrained"
    )
    axes_flat = np.atleast_1d(axes).ravel()
    for ax, r in zip(axes_flat, results):
        vmax = max(0.35, 0.95 * float(np.max(r["v"])))
        ax.imshow(
            r["v"],
            aspect="auto",
            origin="upper",
            interpolation="nearest",
            extent=[0.0, r["L"], r["t_end"], 0.0],
            vmin=0.0,
            vmax=vmax,
        )
        title = rf"{r['label']}" + "\n" + rf"$F={r['F']:g}$, $k={r['k']:g}$"
        note = str(r.get("note", ""))
        if note:
            title += "\n" + note
        ax.set_title(title, fontsize=8)
        ax.set_xlabel(r"$x$", fontsize=8)
        ax.set_ylabel(r"$t$", fontsize=8)
        ax.tick_params(labelsize=7)
        peaks = r.get("peaks", ("?", "?", "?"))
        print(
            f"  {r['label']:<26} F={r['F']:.5f} k={r['k']:.5f} "
            f"L={r['L']:g} vmax={r['v'].max():.3f} peaks={peaks[0]}→{peaks[1]}→{peaks[2]}"
        )
    for ax in axes_flat[n_panel:]:
        ax.set_visible(False)
    fig.suptitle(suptitle, fontsize=11)
    fig.savefig(out_path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out_path}")


def _save_kymograph(result: dict, out_path: Path, title: str) -> None:
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig, ax = plt.subplots(figsize=(5.2, 7.2), layout="constrained")
    im = ax.imshow(
        result["v"],
        aspect="auto",
        origin="upper",
        interpolation="nearest",
        extent=[0.0, result["L"], result["t_end"], 0.0],
        vmin=0.0,
        vmax=max(0.4, float(np.max(result["v"]))),
    )
    fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04, label=r"$v$")
    ax.set_xlabel(r"$x$")
    ax.set_ylabel(r"$t$")
    ax.set_yticks(np.linspace(0.0, result["t_end"], 5))
    ax.set_title(title, fontsize=10)
    fig.savefig(out_path, dpi=160, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out_path}")


def _scale_cases(cases: list[dict], *, quick: bool) -> list[dict]:
    if not quick:
        return [dict(c) for c in cases]
    out = []
    for c in cases:
        d = dict(c)
        d["n"] = max(80, int(round(int(c.get("n", NISHIURA_N_SHORT)) * 0.32)))
        d["t_end"] = min(float(c.get("t_end", NISHIURA_T)), 500.0)
        if "t_prep" in d:
            d["t_prep"] = min(float(d["t_prep"]), 250.0)
        if "t_settle" in d:
            d["t_settle"] = min(float(d["t_settle"]), 150.0)
        d["n_kymo"] = 80
        out.append(d)
    return out


def main() -> None:
    parser = argparse.ArgumentParser(description="Gray–Scott 1D (Nishiura–Ueyama conditions)")
    parser.add_argument("--quick", action="store_true")
    parser.add_argument("--long", action="store_true", help="also run Ueyama Fig. 1.1 (L=1.6, N=1500)")
    parser.add_argument(
        "--catalog",
        action="store_true",
        help="Ueyama / Nishiura–Ueyama 1D regimes (not the old 2D-style 10 names)",
    )
    parser.add_argument(
        "--old-sweep",
        action="store_true",
        help="recompute the old 10 (F,k) under paper numerics",
    )
    parser.add_argument(
        "--verify",
        action="store_true",
        help="run the documented 1D pattern list and save a verification grid",
    )
    args = parser.parse_args()
    quick = args.quick or os.environ.get("GRAY_SCOTT_1D_QUICK") == "1"
    here = Path(__file__).resolve().parent
    results = here / "results"

    if not args.catalog and not args.old_sweep and not args.verify:
        n_short = 160 if quick else NISHIURA_N_SHORT
        t_short = 400.0 if quick else NISHIURA_T
        r_short = simulate_gs1d_nishiura(n=n_short, t_end=t_short)
        print(
            f"short: L={r_short['L']} N={r_short['n']} dx={r_short['dx']:.4g} "
            f"dt={r_short['dt']:.4g} steps={r_short['n_steps']} vmax={r_short['v'].max():.3f}"
        )
        _save_kymograph(
            r_short,
            results / "gray_scott_1d.png",
            (
                rf"Gray–Scott 1D self-replication (Nishiura–Ueyama)"
                "\n"
                rf"$F={NISHIURA_F}$, $k={NISHIURA_K}$, $L={r_short['L']}$, "
                rf"$N={r_short['n']}$, Neumann"
            ),
        )

    if args.long and not quick:
        r_long = simulate_gs1d_nishiura(
            L=NISHIURA_L_LONG, n=NISHIURA_N_LONG, t_end=NISHIURA_T
        )
        print(
            f"long: L={r_long['L']} N={r_long['n']} dx={r_long['dx']:.4g} "
            f"dt={r_long['dt']:.4g} steps={r_long['n_steps']} vmax={r_long['v'].max():.3f}"
        )
        _save_kymograph(
            r_long,
            results / "gray_scott_1d_L1p6.png",
            (
                rf"Gray–Scott 1D (Ueyama 1999 Fig. 1.1)"
                "\n"
                rf"$F={NISHIURA_F}$, $k={NISHIURA_K}$, $L={r_long['L']}$, "
                rf"$N={r_long['n']}$, Neumann"
            ),
        )

    if args.catalog or args.old_sweep or args.verify:
        from concurrent.futures import ProcessPoolExecutor, as_completed

        jobs: list[tuple[str, Path, str, list[dict]]] = []
        if args.verify:
            jobs.append(
                (
                    "verify",
                    results / "gray_scott_1d_pattern_verify.png",
                    "Gray–Scott 1D — documented patterns (this run)",
                    _scale_cases(PATTERN_VERIFY_CASES, quick=quick),
                )
            )
        if args.catalog:
            jobs.append(
                (
                    "nishiura",
                    results / "gray_scott_1d_nishiura_catalog.png",
                    "Gray–Scott 1D — Nishiura–Ueyama regimes (Neumann, $D_u=2\\times10^{-5}$, $D_v=10^{-5}$)",
                    _scale_cases(NISHIURA_CASES, quick=quick),
                )
            )
        if args.old_sweep:
            old = []
            for c in OLD_ATLAS_SWEEP:
                d = dict(c)
                d["L"] = 0.5
                d["n"] = 250 if quick else 400
                d["t_end"] = 500.0 if quick else 8000.0
                d["n_kymo"] = 80 if quick else 200
                old.append(d)
            jobs.append(
                (
                    "old",
                    results / "gray_scott_1d_old_sweep.png",
                    "Old 10 $(F,k)$ under Nishiura numerics (names are not Nishiura 1D terms)",
                    old,
                )
            )

        for tag, out_path, title, cases in jobs:
            print(f"=== {tag}: {len(cases)} cases ===")
            done: list[dict | None] = [None] * len(cases)
            with ProcessPoolExecutor(max_workers=min(8, len(cases))) as ex:
                futs = {ex.submit(_run_case, c): i for i, c in enumerate(cases)}
                for fut in as_completed(futs):
                    i = futs[fut]
                    try:
                        done[i] = fut.result()
                        print(f"  finished {done[i]['label']}")
                    except Exception as exc:
                        print(f"  FAILED {cases[i]['label']}: {exc}")
                        n = int(cases[i].get("n", 80))
                        done[i] = {
                            "label": cases[i]["label"],
                            "cite": cases[i].get("cite", ""),
                            "F": float(cases[i].get("F", 0.0)),
                            "k": float(cases[i].get("k", 0.0)),
                            "L": float(cases[i].get("L", 1.0)),
                            "t_end": float(cases[i].get("t_end", 1.0)),
                            "v": np.zeros((80, n)),
                            "peaks": ("?", "?", "?"),
                        }
            _save_catalog([r for r in done if r is not None], out_path, title)


if __name__ == "__main__":
    main()
