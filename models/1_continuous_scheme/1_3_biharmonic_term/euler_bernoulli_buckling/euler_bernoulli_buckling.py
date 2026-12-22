"""
Euler–Bernoulli 軸方向座屈の 4 段（1D、周期境界、スペクトル半陰式 FFT）。

オーバーダンプ。圧縮 P を正とする。無負荷形状を h_0 とする。

  μ ∂h/∂t = -P ∂²h/∂x² - EI ∂⁴(h-h_0)/∂x⁴ - k_s (h-h_0)

段:
  1. 瞬間荷重。k_s=0, h_0=0, P=P_0（一定）。線形なので振幅は指数関数的に増える。
  2. 段 1 に Winkler 基盤 k_s h。
  3. 段 2 の一定荷重を成長に置き換える。投影長 L は固定、ΔL=ν t。
     無負荷形状は平坦なので、基準長さは投影長 L。
       L_arc = ∫ sqrt(1+h_x²) dx
       P = (ES/L) (ΔL - (L_arc - L))
     傾きが小さい極限は (ES/L)(ΔL - ½∫ h_x² dx)。
  4. 段 3 に ∂t h_0 = (h-h_0)/τ_p。軸力の基準長さは h_0 の曲線長
     L_0 = ∫ sqrt(1+(h_0)_x²) dx（h_0=0 なら L_0=L で段 3 に一致）。
       P = (ES/L_0) (ΔL - (L_arc(h) - L_0))
     t >= t_release では P=0（除荷）。比較用に τ_p=∞（h_0=0 のまま除荷）も走らせる。

半陰式（P^n と h_0^n は陽、h^{n+1} は陰）。角波数 k について

  ĥ^{n+1} = [ ĥ^n + (Δt/μ)(EI k^4 + k_s) ĥ_0^n ]
            / [ 1 + (Δt/μ)(EI k^4 + k_s - P^n k^2) ]

h_0=0 のとき従来の更新式に一致する。h_0 は陰的に緩和する。

P_0 は、純粋梁の最速モードの成長率 σ_max=P²/(4 EI μ) が
σ_max * t_end = TARGET_EFOLDS となる値。既定 60 year では P_c=2√(EI k_s)
のおよそ 1.6 倍になり、終端振幅は数 mm になる。短縮実行でも同じ規則。

単位: 長さ [mm], 時間 [year]。短縮は環境変数 EULER_BUCKLING_STEPS。
"""
from __future__ import annotations

import os
from dataclasses import dataclass
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

# ---- 論文 tab:simulation_parameters / M1 representative parameters ----
R_I_MM = 1.5  # 内半径 r_i [mm]
T_W_MM = 0.1  # 壁厚 t_w [mm]
R_O_MM = R_I_MM + T_W_MM  # r_o = r_i + t_w [mm]

L_MM = 100.0  # 計算領域長 L_0 [mm]
E_YOUNG = 1.0  # E [N/mm²]
K_S = 0.001  # k_s [N/mm³]（foundation stiffness）

# 幾何から導出: I [mm⁴], S [mm²]
I_SECOND = (np.pi / 4.0) * (R_O_MM**4 - R_I_MM**4)
S_AREA = np.pi * (R_O_MM**2 - R_I_MM**2)
EI = E_YOUNG * I_SECOND

MU = 0.016  # μ [N·year/mm²]
NU_ELONGATION_MM_PER_YR = 0.612  # ν: ΔL(t) = ν t [mm/year]

N_GRID = 1000
DT = 0.05  # Δt [year]
T_MAX = 60.0  # t_max [year]
IC_STD = 0.001  # 初期摂動の標準偏差 [mm]
RNG_SEED = 1
RECORD_STRIDE = 20  # 出力間隔 [steps]

TAU_P_YEAR = 2.0  # 塑性: h_0 が h に近づく時定数 [year]
T_RELEASE_YEAR = 52.0  # 段 4 で P=0 にする時刻 [year]
# 純粋梁の最速モードが実行時間で e^{この値} 倍になる P_0。終端 |h| が数 mm。
TARGET_EFOLDS = 11.0
# 半陰式の不安定モードが符号反転しないよう dt*σ を抑える。
SIGMA_DT_MAX = 0.2


@dataclass
class BucklingRun:
    name: str
    x: np.ndarray
    t_rec: np.ndarray
    h_hist: np.ndarray
    h0_hist: np.ndarray | None
    times_full: np.ndarray
    p_hist: np.ndarray
    p_bar_hist: np.ndarray
    t_release: float | None


def _wave_numbers(n: int, dx: float) -> np.ndarray:
    return 2.0 * np.pi * np.fft.fftfreq(n, d=dx)


def periodic_derivative(h: np.ndarray, dx: float, order: int) -> np.ndarray:
    """周期境界での空間微分（スペクトル）。"""
    k = _wave_numbers(h.shape[0], dx)
    h_hat = np.fft.fft(h)
    return np.real(np.fft.ifft((1j * k) ** order * h_hat))


def arc_length(h: np.ndarray, dx: float) -> float:
    """曲線長 ∫ sqrt(1+h_x²) dx。周期格子では Σ f_i Δx。平坦なら投影長に一致する。"""
    hx = periodic_derivative(h, dx, 1)
    return float(np.sum(np.sqrt(1.0 + hx * hx)) * dx)


def winkler_critical_load(ei: float, k_s: float) -> float:
    """P_c = 2 √(EI k_s)。k_s=0 なら最長モードの Euler 荷重。"""
    if k_s <= 0.0:
        return 0.0
    return float(2.0 * np.sqrt(ei * k_s))


def step_load(ei: float, mu: float, t_end: float, dt: float) -> float:
    """純粋梁の σ_max * t_end = TARGET_EFOLDS となる圧縮 P_0。"""
    t_end = max(float(t_end), float(dt))
    sigma = TARGET_EFOLDS / t_end
    sigma = min(sigma, SIGMA_DT_MAX / dt)
    return float(np.sqrt(sigma * 4.0 * ei * mu))


def semi_implicit_step(
    h: np.ndarray,
    h0: np.ndarray,
    dx: float,
    dt: float,
    mu: float,
    ei: float,
    k_s: float,
    p_n: float,
) -> np.ndarray:
    """ĥ^{n+1} = [ĥ^n + (dt/μ)(EI k^4+k_s) ĥ_0] / [1 + (dt/μ)(EI k^4+k_s - P k^2)]."""
    k = _wave_numbers(h.shape[0], dx)
    stiff = ei * k**4 + k_s
    h_hat = np.fft.fft(h)
    h0_hat = np.fft.fft(h0)
    numer = h_hat + (dt / mu) * stiff * h0_hat
    denom = 1.0 + (dt / mu) * (stiff - p_n * k**2)
    denom = np.where(np.abs(denom) < 1e-30, 1e-30, denom)
    return np.real(np.fft.ifft(numer / denom))


def relax_reference(h0: np.ndarray, h: np.ndarray, dt: float, tau_p: float) -> np.ndarray:
    """陰的: (h_0^{n+1}-h_0^n)/Δt = (h^{n+1}-h_0^{n+1})/τ_p。τ が無限なら据え置く。"""
    if not np.isfinite(tau_p):
        return h0
    return (h0 + (dt / tau_p) * h) / (1.0 + dt / tau_p)


def _loads(
    h: np.ndarray,
    h0: np.ndarray,
    t: float,
    dx: float,
    *,
    load: str,
    p0: float,
    geometric: bool,
    es_over_l: float,
    l_mm: float,
    nu: float,
    t_release: float | None,
) -> tuple[float, float]:
    """戻り値は (方程式に入れる P, 成長駆動 P_bar)。除荷後の P は 0。

    幾何荷重では基準長さを無負荷形状の曲線長 L_0 にする。
    h_0=0 なら L_0=L となり、P=(ES/L)(ΔL-(L_arc(h)-L)) に戻る。
    """
    if load == "step":
        p_bar = p0
        p = 0.0 if t_release is not None and t >= t_release else p0
        return p, p_bar
    delta_l = nu * t
    if not geometric:
        p_bar = es_over_l * delta_l
        if t_release is not None and t >= t_release:
            return 0.0, p_bar
        return p_bar, p_bar
    l0 = arc_length(h0, dx)
    l_arc = arc_length(h, dx)
    # ES/L_0。es_over_l は ES/L（投影長）。
    scale = es_over_l * (l_mm / l0)
    p_bar = scale * delta_l
    if t_release is not None and t >= t_release:
        return 0.0, p_bar
    return scale * (delta_l - (l_arc - l0)), p_bar


def simulate(
    name: str,
    *,
    k_s: float,
    load: str,
    p0: float,
    geometric: bool,
    tau_p: float = np.inf,
    t_release: float | None = None,
    l_mm: float = L_MM,
    n_grid: int = N_GRID,
    dt: float = DT,
    n_steps: int | None = None,
    ei: float = EI,
    mu: float = MU,
    e_young: float = E_YOUNG,
    s_area: float = S_AREA,
    nu_mm_per_yr: float = NU_ELONGATION_MM_PER_YR,
    ic_std: float = IC_STD,
    seed: int = RNG_SEED,
    record_stride: int = RECORD_STRIDE,
) -> BucklingRun:
    """周期格子 x ∈ [0, L)。戻り値に記録した h, h_0, P, P_bar。"""
    if load not in ("step", "growth"):
        raise ValueError(f"unknown load: {load}")
    if n_steps is None:
        n_steps = int(round(T_MAX / dt))
    dx = l_mm / n_grid
    x = np.linspace(0.0, l_mm, n_grid, endpoint=False)
    rng = np.random.default_rng(seed)
    h = rng.normal(0.0, ic_std, size=n_grid)
    h0 = np.zeros(n_grid, dtype=np.float64)
    track_h0 = np.isfinite(tau_p)

    es_over_l = e_young * s_area / l_mm
    times_full = np.arange(n_steps + 1, dtype=np.float64) * dt
    p_hist = np.zeros(n_steps + 1)
    p_bar_hist = np.zeros(n_steps + 1)
    p_hist[0], p_bar_hist[0] = _loads(
        h,
        h0,
        0.0,
        dx,
        load=load,
        p0=p0,
        geometric=geometric,
        es_over_l=es_over_l,
        l_mm=l_mm,
        nu=nu_mm_per_yr,
        t_release=t_release,
    )

    rows = (n_steps // record_stride) + 2
    h_hist = np.zeros((rows, n_grid))
    h0_hist = np.zeros((rows, n_grid)) if track_h0 else None
    t_rec = np.zeros(rows)
    ri = 0
    h_hist[ri] = h
    if h0_hist is not None:
        h0_hist[ri] = h0
    t_rec[ri] = 0.0
    ri += 1

    for step in range(n_steps):
        t_n = step * dt
        p_n, _ = _loads(
            h,
            h0,
            t_n,
            dx,
            load=load,
            p0=p0,
            geometric=geometric,
            es_over_l=es_over_l,
            l_mm=l_mm,
            nu=nu_mm_per_yr,
            t_release=t_release,
        )
        h = semi_implicit_step(h, h0, dx, dt, mu, ei, k_s, p_n)
        if track_h0:
            h0 = relax_reference(h0, h, dt, tau_p)
        t_np1 = (step + 1) * dt
        p_hist[step + 1], p_bar_hist[step + 1] = _loads(
            h,
            h0,
            t_np1,
            dx,
            load=load,
            p0=p0,
            geometric=geometric,
            es_over_l=es_over_l,
            l_mm=l_mm,
            nu=nu_mm_per_yr,
            t_release=t_release,
        )
        if (step + 1) % record_stride == 0 or step + 1 == n_steps:
            if ri < rows:
                h_hist[ri] = h
                if h0_hist is not None:
                    h0_hist[ri] = h0
                t_rec[ri] = t_np1
                ri += 1

    if not np.isfinite(h_hist[:ri]).all():
        raise RuntimeError(f"{name}: h became non-finite")
    return BucklingRun(
        name=name,
        x=x,
        t_rec=t_rec[:ri],
        h_hist=h_hist[:ri],
        h0_hist=None if h0_hist is None else h0_hist[:ri],
        times_full=times_full,
        p_hist=p_hist,
        p_bar_hist=p_bar_hist,
        t_release=t_release,
    )


def _profile_rows(t_rec: np.ndarray) -> list[int]:
    """終端側の 4 時刻。指数関数的成長でも形状が見える。"""
    if len(t_rec) == 1:
        return [0]
    targets = (0.55, 0.75, 0.9, 1.0)
    t_end = float(t_rec[-1])
    idxs = [int(np.argmin(np.abs(t_rec - frac * t_end))) for frac in targets]
    out: list[int] = []
    for idx in idxs:
        if idx not in out:
            out.append(idx)
    return out


def _kymograph(ax, run: BucklingRun, l_mm: float) -> None:
    """t=0 を下、時間は上向き。"""
    extent = [0.0, l_mm, float(run.t_rec[0]), float(run.t_rec[-1])]
    im = ax.imshow(
        run.h_hist,
        aspect="auto",
        extent=extent,
        interpolation="bilinear",
        origin="lower",
        cmap="viridis",
    )
    if run.t_release is not None and run.t_rec[0] <= run.t_release <= run.t_rec[-1]:
        ax.axhline(run.t_release, color="w", lw=0.8, ls="--")
    ax.set_xlabel("x [mm]")
    ax.set_ylabel("t [year]")
    ax.figure.colorbar(im, ax=ax, fraction=0.046, pad=0.04)


def _profiles(ax, run: BucklingRun, elastic_final: np.ndarray | None) -> None:
    for idx in _profile_rows(run.t_rec):
        ax.plot(run.x, run.h_hist[idx], label=rf"$h$  $t={run.t_rec[idx]:.0f}$")
    if run.h0_hist is not None:
        ax.plot(
            run.x,
            run.h0_hist[-1],
            "k--",
            lw=1.2,
            label=rf"$h_0$  $t={run.t_rec[-1]:.0f}$",
        )
    if elastic_final is not None:
        ax.plot(
            run.x,
            elastic_final,
            color="purple",
            ls=":",
            lw=1.6,
            label="elastic unload",
        )
    ax.set_xlim(0.0, L_MM)
    ax.set_xlabel("x [mm]")
    ax.set_ylabel("h [mm]")
    ax.legend(loc="upper right", fontsize=6, framealpha=0.9)


def _load_panel(ax, run: BucklingRun, p_bar_label: str | None) -> None:
    ax.plot(run.times_full, run.p_hist, label=r"$P(t)$")
    if p_bar_label is not None:
        ax.plot(run.times_full, run.p_bar_hist, "--", label=p_bar_label)
    if run.t_release is not None and 0.0 <= run.t_release <= float(run.times_full[-1]):
        ax.axvline(run.t_release, color="0.4", lw=0.8, ls="--")
    ax.set_xlabel("t [year]")
    ax.set_ylabel("P [N]")
    ax.legend(loc="best", fontsize=7)


def plot_hierarchy(
    runs: list[BucklingRun],
    elastic_final: np.ndarray | None,
    out: Path,
    p0: float,
    p_c: float,
) -> None:
    fig, axes = plt.subplots(4, 3, figsize=(14, 12), constrained_layout=True)
    for row, run in enumerate(runs):
        _kymograph(axes[row, 0], run, L_MM)
        amp = float(np.max(np.abs(run.h_hist)))
        t1 = float(run.t_rec[-1])
        axes[row, 0].set_title(
            f"{run.name}   t=0–{t1:.0f} year   max|h|={amp:.2f} mm",
            fontsize=10,
        )
        overlay = elastic_final if row == 3 else None
        _profiles(axes[row, 1], run, overlay)
        p_bar_label = None
        if row == 2:
            p_bar_label = r"$\bar P=ES\Delta L/L$"
        elif row == 3:
            p_bar_label = r"$\bar P=ES\Delta L/L_0$"
        _load_panel(axes[row, 2], run, p_bar_label)
    axes[0, 2].set_title(rf"$P_0={p0:.4f}$ N  ($P_c={p_c:.4f}$ N)", fontsize=10)
    p_max = max(float(np.max(np.abs(run.p_bar_hist))) for run in runs)
    p_max = max(p_max, max(float(np.max(np.abs(run.p_hist))) for run in runs))
    for row in range(len(runs)):
        axes[row, 2].set_ylim(0.0, p_max * 1.08)
    fig.savefig(out, dpi=150)
    plt.close(fig)


def plot_growth(run: BucklingRun, out: Path) -> None:
    fig, (ax0, ax1) = plt.subplots(
        2, 1, figsize=(10, 7), gridspec_kw={"height_ratios": [2.2, 1]}, constrained_layout=True
    )
    _kymograph(ax0, run, L_MM)
    ax0.set_title(
        r"Growth buckling — $P=(ES/L)(\Delta L-(L_{\mathrm{arc}}-L))$, "
        r"$t=0$ at bottom"
    )
    ax1.plot(run.times_full, run.p_hist, label=r"$P(t)$ (arc length)")
    ax1.plot(run.times_full, run.p_bar_hist, "--", label=r"$\bar P(t)=ES\Delta L/L$")
    ax1.set_xlabel("t [year]")
    ax1.set_ylabel("load scale [N]")
    ax1.legend(loc="best", fontsize=9)
    ax1.set_title(r"$P$ from $\Delta L(t)-(L_{\mathrm{arc}}-L)$")
    fig.savefig(out, dpi=150)
    plt.close(fig)


def _n_steps_from_env(dt: float) -> int:
    env_steps = os.environ.get("EULER_BUCKLING_STEPS")
    if env_steps:
        return int(env_steps)
    return int(round(T_MAX / dt))


def main() -> None:
    out_dir = Path(__file__).resolve().parent / "results"
    out_dir.mkdir(parents=True, exist_ok=True)
    n_steps = _n_steps_from_env(DT)
    t_end = n_steps * DT
    p_c = winkler_critical_load(EI, K_S)
    p0 = step_load(EI, MU, t_end, DT)
    release = T_RELEASE_YEAR if T_RELEASE_YEAR < t_end else None

    common = dict(n_steps=n_steps, p0=p0)
    pure = simulate(
        "1. Euler–Bernoulli step load",
        k_s=0.0,
        load="step",
        geometric=False,
        **common,
    )
    winkler = simulate(
        "2. + Winkler $k_s$",
        k_s=K_S,
        load="step",
        geometric=False,
        **common,
    )
    growth = simulate(
        "3. Growth, arc-length $P$",
        k_s=K_S,
        load="growth",
        geometric=True,
        **common,
    )
    plastic = simulate(
        "4. Plastic $h_0$, unload",
        k_s=K_S,
        load="growth",
        geometric=True,
        tau_p=TAU_P_YEAR,
        t_release=release,
        **common,
    )
    elastic_final = None
    if release is not None:
        elastic = simulate(
            "4b. Elastic unload",
            k_s=K_S,
            load="growth",
            geometric=True,
            tau_p=np.inf,
            t_release=release,
            **common,
        )
        elastic_final = elastic.h_hist[-1]

    plot_hierarchy(
        [pure, winkler, growth, plastic],
        elastic_final,
        out_dir / "euler_bernoulli_buckling_hierarchy.png",
        p0,
        p_c,
    )
    plot_growth(growth, out_dir / "euler_bernoulli_buckling.png")

    print(
        f"t_end={t_end:.2f} year  P_c={p_c:.6f} N  P_0={p0:.6f} N  "
        f"P_0/P_c={p0 / p_c if p_c else float('nan'):.3f}  release={release}"
    )
    for run in (pure, winkler, growth, plastic):
        print(
            f"  {run.name}: max|h|={np.max(np.abs(run.h_hist)):.4f} mm  "
            f"P_end={run.p_hist[-1]:.4f} N"
        )


if __name__ == "__main__":
    main()
