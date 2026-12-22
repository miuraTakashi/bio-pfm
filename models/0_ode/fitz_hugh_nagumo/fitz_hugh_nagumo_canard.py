"""
FitzHugh-Nagumo のカナード現象の数値確認（fitz_hugh_nagumo.md「カナード現象」節の図）。
dv/dt = v - v^3/3 - w + I,  dw/dt = (v + a - b*w)/tau

(a) I = 0（興奮性）: 閾値付近の摂動で、軌道が v-ヌルクラインの中央枝（不安定枝）に沿う。
(b) 応答の最大値 vs 摂動量: tau=10 では連続的（準閾値）、tau=100 では急峻。
(c) 亜臨界 Hopf 点 I_H の手前で生まれる不安定周期軌道（Poincaré 写像の不動点として求める）と安定な緩和振動。
(d) 周期軌道の振幅 vs I（不安定枝は鞍状点分岐 I_sn で緩和振動と合流する）。
"""
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

A, B = 0.7, 0.8


def rhs(t, y, I, tau):
    v, w = y
    return [v - v**3 / 3 - w + I, (v + A - B * w) / tau]


def fixed_point(I):
    """v* < 0 の平衡点（b < 1 なので平衡点は 1 個）。"""
    r = np.roots([-1 / 3, 0, 1 - 1 / B, I - A / B])
    v = r[np.abs(r.imag) < 1e-9].real.min()
    return v, (v + A) / B


def hopf_point(tau):
    return brentq(lambda I: 1 - fixed_point(I)[0] ** 2 - B / tau, 0, 0.6)


def integrate(y0, I, tau, t_end, max_step=0.05):
    return solve_ivp(rhs, (0, t_end), y0, args=(I, tau), method="LSODA",
                     rtol=1e-10, atol=1e-12, max_step=max_step)


def peak_response(d, I, tau):
    v0, w0 = fixed_point(I)
    return integrate([v0 + d, w0], I, tau, 20 * tau).y[0].max()


def threshold(I, tau, n_bisect=40):
    """応答の最大値が 0.5 を横切る摂動量 d_c（二分法）。"""
    lo, hi = 0.0, 1.0
    for _ in range(n_bisect):
        mid = 0.5 * (lo + hi)
        if peak_response(mid, I, tau) < 0.5:
            lo = mid
        else:
            hi = mid
    return hi


def late_part(sol, frac=0.85):
    m = sol.t > frac * sol.t[-1]
    return sol.y[0][m], sol.y[1][m]


def stable_cycle(I, tau):
    """大きく蹴った初期値から前進積分（安定な緩和振動、なければ平衡点へ収束）。"""
    v0, w0 = fixed_point(I)
    return late_part(integrate([2.0, w0], I, tau, 60 * tau, max_step=0.2))


def return_map(s, I, tau):
    """Poincaré 断面 {v = v*, w > w*} 上の 1 周写像 s -> P(s)（s = w - w*）。"""
    v0, w0 = fixed_point(I)
    kw = dict(method="DOP853", rtol=1e-12, atol=1e-14)
    first = solve_ivp(rhs, (0, 2.0), [v0, w0 + s], args=(I, tau), **kw)  # 断面から離れる

    def hit(t, y, *args):
        return y[0] - v0
    hit.direction = -1
    hit.terminal = True
    sol = solve_ivp(rhs, (2.0, 50 * tau), first.y[:, -1], args=(I, tau), events=hit, **kw)
    return sol.y_events[0][0][1] - w0


def unstable_cycle(I, tau):
    """不安定周期軌道を P(s) = s の根として求める（内側は平衡点へ、外側は緩和振動へ向かうので符号が変わる）。"""
    g = lambda s: return_map(s, I, tau) - s
    hi = 0.02
    while g(hi) < 0:
        hi *= 1.5
    s = brentq(g, 1e-6, hi, xtol=1e-13)
    v0, w0 = fixed_point(I)
    sol = solve_ivp(rhs, (0, 6 * tau), [v0, w0 + s], args=(I, tau), method="DOP853",
                    rtol=1e-12, atol=1e-14, max_step=0.05)
    return sol.y[0], sol.y[1]


def fold_of_cycles(tau, I_H):
    """安定な緩和振動が消える I_sn（二分法）。"""
    lo, hi = I_H - 0.05, I_H
    for _ in range(22):
        mid = 0.5 * (lo + hi)
        v, _ = stable_cycle(mid, tau)
        if v.max() - v.min() > 1.0:
            hi = mid
        else:
            lo = mid
    return hi


def main():
    tau = 10.0
    I_H = hopf_point(tau)
    I_sn = fold_of_cycles(tau, I_H)
    print(f"tau={tau}: I_H={I_H:.4f}, I_sn={I_sn:.4f}, bistable width={I_H - I_sn:.4f}")

    fig, axes = plt.subplots(2, 2, figsize=(11, 9))
    vv = np.linspace(-2.3, 2.3, 400)

    # (a) 閾値付近の軌道（I = 0）
    ax = axes[0, 0]
    I = 0.0
    v0, w0 = fixed_point(I)
    d_c = threshold(I, tau)
    ax.plot(vv, vv - vv**3 / 3 + I, "r--", lw=1, label="v-nullcline")
    ax.plot(vv, (vv + A) / B, "g--", lw=1, label="w-nullcline")
    offsets = [-1e-2, -1e-4, -1e-6, 1e-6, 1e-4, 1e-2]
    cmap = plt.get_cmap("coolwarm")
    for k, e in enumerate(offsets):
        sol = integrate([v0 + d_c + e, w0], I, tau, 20 * tau)
        ax.plot(sol.y[0], sol.y[1], color=cmap(k / (len(offsets) - 1)), lw=1.2,
                label=f"$d_c{e:+.0e}$")
    ax.plot(v0, w0, "ko", ms=5)
    ax.set_xlim(-2.3, 2.3)
    ax.set_ylim(-1.0, 1.8)
    ax.set_xlabel("v")
    ax.set_ylabel("w")
    ax.set_title(f"(a) I=0, tau={tau:g}: perturbation $v^*+d$ near threshold $d_c$={d_c:.4f}")
    ax.legend(fontsize=7, loc="upper left")
    ax.grid(True, alpha=0.3)

    # (b) 応答の最大値 vs 摂動量（tau = 10, 100）
    ax = axes[0, 1]
    x = np.linspace(-0.02, 0.02, 41)
    for t_, c in [(10.0, "C0"), (100.0, "C3")]:
        dc = threshold(I, t_)
        pk = [peak_response(dc + xi, I, t_) for xi in x]
        ax.plot(x, pk, "o-", color=c, ms=3, label=f"tau={t_:g} ($d_c$={dc:.4f})")
    ax.set_xlabel("$d - d_c$")
    ax.set_ylabel("max v(t)")
    ax.set_title("(b) peak response vs perturbation (I=0)")
    ax.legend(fontsize=8)
    ax.grid(True, alpha=0.3)

    # (c) 不安定周期軌道の族と安定な緩和振動
    ax = axes[1, 0]
    I_list = I_H - np.array([0.05, 0.3, 0.6, 0.9, 0.99]) * (I_H - I_sn)
    ax.plot(vv, vv - vv**3 / 3 + I_list[-1], "r--", lw=1, label=f"v-nullcline (I={I_list[-1]:.4f})")
    ax.plot(vv, (vv + A) / B, "g--", lw=1, label="w-nullcline")
    for k, I in enumerate(I_list):
        v, w = unstable_cycle(I, tau)
        ax.plot(v, w, color=plt.get_cmap("viridis")(k / len(I_list)), lw=1.5,
                label=f"unstable cycle, I={I:.4f}")
    v, w = stable_cycle(I_list[-1], tau)
    ax.plot(v, w, "k-", lw=1, alpha=0.6, label="stable relaxation oscillation")
    ax.set_xlim(-2.3, 2.3)
    ax.set_ylim(-1.0, 1.8)
    ax.set_xlabel("v")
    ax.set_ylabel("w")
    ax.set_title(f"(c) cycles for $I_{{sn}}<I<I_H$ (tau={tau:g})")
    ax.legend(fontsize=7, loc="upper left")
    ax.grid(True, alpha=0.3)

    # (d) 振幅 vs I
    ax = axes[1, 1]
    I_u = I_H - np.concatenate([np.linspace(0.0, 0.99, 34)[1:], [0.995, 0.999]]) * (I_H - I_sn)
    amp_u = [np.ptp(unstable_cycle(I, tau)[0]) for I in I_u]
    I_s = np.linspace(I_sn + 1e-5, I_H + 0.02, 15)
    amp_s = [np.ptp(stable_cycle(I, tau)[0]) for I in I_s]
    ax.plot(I_u, amp_u, "o--", color="C1", ms=3, label="unstable cycle")
    ax.plot(I_s, amp_s, "o-", color="k", ms=3, label="stable relaxation oscillation")
    ax.plot([I_sn - 0.005, I_H], [0, 0], "b-", lw=2, label="stable equilibrium")
    ax.plot([I_H, I_H + 0.02], [0, 0], "b:", lw=2, label="unstable equilibrium")
    ax.axvline(I_H, color="gray", lw=0.8)
    ax.axvline(I_sn, color="gray", lw=0.8)
    ax.text(I_H, 3.9, " $I_H$", fontsize=9)
    ax.text(I_sn, 3.9, "$I_{sn}$ ", fontsize=9, ha="right")
    ax.set_xlabel("I")
    ax.set_ylabel("peak-to-peak amplitude of v")
    ax.set_title("(d) subcritical Hopf: bistability between $I_{sn}$ and $I_H$")
    ax.set_ylim(-0.2, 4.2)
    ax.legend(fontsize=8, loc="center left")
    ax.grid(True, alpha=0.3)

    plt.tight_layout()
    out = Path(__file__).resolve().parent / "results" / "fitz_hugh_nagumo_canard.png"
    plt.savefig(out, dpi=150)
    plt.close(fig)
    print(f"Saved: {out}")


if __name__ == "__main__":
    main()
