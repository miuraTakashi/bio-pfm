"""Make rotating isosurface GIFs for mobility-gate cases (same style as a0_rotate.gif)."""
from __future__ import annotations

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.animation import FuncAnimation, PillowWriter

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import phase_field_branching_3d as m3  # noqa: E402

RAW, OUT = HERE / "results_raw", HERE / "results"
CASES = [
    ("a0.03_nogate", (0.93, 0.72, 0.25)),
    ("a0.03_lw1.5", (0.45, 0.70, 0.90)),
    ("a0.04_nogate", (0.93, 0.72, 0.25)),
    ("a0.04_lw1.5", (0.45, 0.70, 0.90)),
    ("a0.06_nogate", (0.93, 0.72, 0.25)),
    ("a0.06_lw1.5", (0.45, 0.70, 0.90)),
]


def make(label: str, base_color: tuple) -> None:
    out = OUT / f"phase_field_branching_3d_mobility_{label}_rotate.gif"
    if out.exists() and out.stat().st_size > 100_000:
        print(f"skip existing {out}", flush=True)
        return
    z = np.load(RAW / f"mobility_{label}.npz")
    u = z["u"].astype(np.float32)
    a = float(label.split("_")[0][1:])
    p = m3.Params3D(n=u.shape[0], a=a)
    final_step = int(z["snap_steps"][-1]) if len(z["snap_steps"]) else 0
    v, f = m3.isosurface(u, p.L, stride=3, sigma=1.0)
    r_max = float(np.max(np.linalg.norm(v, axis=1))) * 1.02
    fig = plt.figure(figsize=(6, 6))
    ax = fig.add_subplot(111, projection="3d")
    m3.draw_surface(ax, v, f, r_max, base=base_color, title=f"mobility {label}, t={final_step * p.dt:.0f}")
    n = 36

    def update(i, ax=ax):
        ax.view_init(elev=24, azim=-58 + 360 * i / n)
        return ()

    FuncAnimation(fig, update, frames=n).save(str(out), writer=PillowWriter(fps=10), dpi=90)
    plt.close(fig)
    print(f"Saved {out}", flush=True)


if __name__ == "__main__":
    for lab, col in CASES:
        make(lab, col)
    print("all done", flush=True)
