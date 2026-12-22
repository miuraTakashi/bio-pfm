"""Compare atlas 1D Gray–Scott settings with Ueyama / Nishiura–Ueyama (1999)."""

from __future__ import annotations

import time

import numpy as np


def lap_periodic(a: np.ndarray) -> np.ndarray:
    return np.roll(a, 1) + np.roll(a, -1) - 2.0 * a


def lap_neumann(a: np.ndarray) -> np.ndarray:
    out = np.empty_like(a)
    out[1:-1] = a[2:] + a[:-2] - 2.0 * a[1:-1]
    out[0] = 2.0 * (a[1] - a[0])
    out[-1] = 2.0 * (a[-2] - a[-1])
    return out


def count_peaks(v: np.ndarray, thresh: float = 0.08) -> int:
    above = v > thresh
    if not np.any(above):
        return 0
    left = np.r_[False, v[1:] >= v[:-1]]
    right = np.r_[v[:-1] >= v[1:], False]
    return int(np.sum(above & left & right))


def simulate(
    *,
    F: float,
    k: float,
    du: float = 2e-5,
    dv: float = 1e-5,
    dx: float,
    domain_size: float,
    sim_length: float,
    bc: str,
    ic: str,
    seed: int = 42,
    n_kymo: int = 80,
):
    n = int(round(domain_size / dx))
    dt = (dx * dx / du) / 4.0
    n_steps = int(round(sim_length / dt))
    df = dt / (dx * dx)
    Fk = F + k
    lap = lap_periodic if bc == "periodic" else lap_neumann
    rng = np.random.default_rng(seed)
    x = np.arange(n, dtype=float)

    if ic == "atlas_tanh":
        u = rng.uniform(0.9, 1.0, size=n)
        v = 1.0 - np.tanh((x + 1.0 - n / 2.0) / 5.0) ** 2 + rng.uniform(0.0, 0.05, size=n)
    elif ic == "localized_small":
        u = np.ones(n)
        v = np.zeros(n)
        mid = slice(n // 2 - max(2, n // 20), n // 2 + max(2, n // 20))
        u[mid] = 0.5
        v[mid] = 0.25
        u += rng.uniform(0.0, 0.01, size=n)
        v += rng.uniform(0.0, 0.01, size=n)
    elif ic == "two_mode":
        xi = np.linspace(0.0, np.pi, n)
        u = 1.0 - 0.15 * (1.0 + np.cos(2.0 * xi))
        v = 0.25 * (1.0 + np.cos(2.0 * xi))
    else:
        raise ValueError(ic)

    rec_interval = max(1, n_steps // n_kymo)
    peak_hist: list[tuple[float, int]] = []
    t0 = time.perf_counter()
    for step in range(n_steps):
        if step % rec_interval == 0:
            peak_hist.append((step * dt, count_peaks(v)))
        uv2 = u * v * v
        ku1 = -uv2 + F * (1.0 - u)
        kv1 = uv2 - Fk * v
        u2, v2 = u + 0.5 * dt * ku1, v + 0.5 * dt * kv1
        uv2 = u2 * v2 * v2
        ku2 = -uv2 + F * (1.0 - u2)
        kv2 = uv2 - Fk * v2
        u3, v3 = u + 0.5 * dt * ku2, v + 0.5 * dt * kv2
        uv2 = u3 * v3 * v3
        ku3 = -uv2 + F * (1.0 - u3)
        kv3 = uv2 - Fk * v3
        u4, v4 = u + dt * ku3, v + dt * kv3
        uv2 = u4 * v4 * v4
        ku4 = -uv2 + F * (1.0 - u4)
        kv4 = uv2 - Fk * v4
        u_rk = u + dt * (ku1 + 2 * ku2 + 2 * ku3 + ku4) / 6.0
        v_rk = v + dt * (kv1 + 2 * kv2 + 2 * kv3 + kv4) / 6.0
        u = u_rk + df * du * lap(u)
        v = v_rk + df * dv * lap(v)
        v = np.maximum(v, 0.0)
        u = np.clip(u, 0.0, 2.0)

    peak_hist.append((n_steps * dt, count_peaks(v)))
    elapsed = time.perf_counter() - t0
    peaks = [p for _, p in peak_hist]
    return {
        "n": n,
        "dt": dt,
        "n_steps": n_steps,
        "elapsed": elapsed,
        "vmax": float(v.max()),
        "vmean": float(v.mean()),
        "peaks_start": peaks[0],
        "peaks_max": max(peaks),
        "peaks_end": peaks[-1],
        "peak_path": peak_hist[:: max(1, len(peak_hist) // 8)],
    }


CASES = [
    dict(
        name="atlas Pulse-splitting panel",
        F=0.040,
        k=0.060,
        dx=0.01,
        domain_size=1.0,
        sim_length=4000.0,
        bc="periodic",
        ic="atlas_tanh",
    ),
    dict(
        name="atlas grid, Nishiura k=0.06075",
        F=0.040,
        k=0.06075,
        dx=0.01,
        domain_size=1.0,
        sim_length=4000.0,
        bc="periodic",
        ic="atlas_tanh",
    ),
    dict(
        name="atlas grid, Neumann, k=0.06075",
        F=0.040,
        k=0.06075,
        dx=0.01,
        domain_size=1.0,
        sim_length=4000.0,
        bc="neumann",
        ic="atlas_tanh",
    ),
    dict(
        name="Ueyama L=0.5 N=250 (dx=0.002)",
        F=0.040,
        k=0.06075,
        dx=0.002,
        domain_size=0.5,
        sim_length=2500.0,
        bc="neumann",
        ic="localized_small",
    ),
    dict(
        name="Ueyama L=0.5 N=250 tanh-IC",
        F=0.040,
        k=0.06075,
        dx=0.002,
        domain_size=0.5,
        sim_length=2500.0,
        bc="neumann",
        ic="atlas_tanh",
    ),
    dict(
        name="Ueyama L=0.5 two-mode IC",
        F=0.040,
        k=0.06075,
        dx=0.002,
        domain_size=0.5,
        sim_length=2500.0,
        bc="neumann",
        ic="two_mode",
    ),
]


if __name__ == "__main__":
    print(f"{'case':<42} n dt    steps  vmax   peaks start→max→end")
    for case in CASES:
        name = case.pop("name")
        r = simulate(**case)
        print(
            f"{name:<42} {r['n']:4d} {r['dt']:.4g} {r['n_steps']:6d}  "
            f"{r['vmax']:.3f}  {r['peaks_start']}→{r['peaks_max']}→{r['peaks_end']}  "
            f"({r['elapsed']:.1f}s)  path={r['peak_path']}"
        )
