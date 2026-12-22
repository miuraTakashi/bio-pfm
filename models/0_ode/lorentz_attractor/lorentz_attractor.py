"""
Lorenz attractor（フォルダ名・ファイル名の lorentz は歴史的綴り）— Mathematica/0_ode/lorentz_attractor/ChaosLorentzAttractor.nb から移植。
dx/dt = sigma*(y-x),  dy/dt = rho*x - y - x*z,  dz/dt = x*y - beta*z
オイラー法で oneStep + NestList 相当。

補助図: 吸引子上の 1 点と、そこから x を 1e-8 ずらした点の 2 軌道を並べ、
差 |δ(t)| の指数増大を最大 Lyapunov 指数（Benettin 法、同じオイラー積分）と比較する。
"""
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt


def one_step(xyz: np.ndarray, sigma: float, rho: float, beta: float, dt: float) -> np.ndarray:
    x, y, z = xyz
    dx = sigma * (y - x)
    dy = rho * x - y - x * z
    dz = x * y - beta * z
    return xyz + dt * np.array([dx, dy, dz])


def run_euler(xyz0, sigma: float, rho: float, beta: float, dt: float, n_steps: int):
    """オイラー法で時系列を計算。"""
    xyz = np.array(xyz0, dtype=float)
    history = [xyz.copy()]
    for _ in range(n_steps - 1):
        xyz = one_step(xyz, sigma, rho, beta, dt)
        history.append(xyz.copy())
    return np.array(history)


def max_lyapunov(xyz0, sigma: float, rho: float, beta: float, dt: float, n_steps: int,
                 d0: float = 1e-8, renorm_every: int = 10) -> float:
    """Benettin 法: 近接軌道の差を定期的に d0 へ戻し、対数伸長率を平均する。"""
    a = np.array(xyz0, dtype=float)
    b = a + np.array([d0, 0.0, 0.0])
    log_sum = 0.0
    for i in range(n_steps):
        a = one_step(a, sigma, rho, beta, dt)
        b = one_step(b, sigma, rho, beta, dt)
        if (i + 1) % renorm_every == 0:
            d = np.linalg.norm(b - a)
            log_sum += np.log(d / d0)
            b = a + (b - a) * (d0 / d)
    return log_sum / (n_steps * dt)


def plot_divergence(xyz_on_attractor, sigma, rho, beta, dt, out: Path, d0: float = 1e-8, t_len: float = 30.0):
    """初期値鋭敏性: 2 軌道の x(t) と差 |δ(t)| の片対数プロット。"""
    n = int(round(t_len / dt))
    a = run_euler(xyz_on_attractor, sigma, rho, beta, dt, n)
    b = run_euler(xyz_on_attractor + np.array([d0, 0.0, 0.0]), sigma, rho, beta, dt, n)
    t = np.arange(n) * dt
    delta = np.linalg.norm(a - b, axis=1)
    lam = max_lyapunov(xyz_on_attractor, sigma, rho, beta, dt, 50_000)

    fig, axes = plt.subplots(1, 2, figsize=(11, 4))
    axes[0].plot(t, a[:, 0], lw=1.0, label="x (reference)")
    axes[0].plot(t, b[:, 0], lw=1.0, ls="--", label=f"x (x0 + {d0:g})")
    axes[0].set_xlabel("t")
    axes[0].set_ylabel("x")
    axes[0].set_title("(a) two trajectories from nearby initial states")
    axes[0].legend(fontsize=8)
    axes[0].grid(True, alpha=0.3)

    axes[1].semilogy(t, delta, lw=1.0, label=r"$|\delta(t)|$")
    axes[1].semilogy(t, d0 * np.exp(lam * t), "k--", lw=1.0,
                     label=rf"$\delta_0 e^{{\lambda_{{\max}} t}}$, $\lambda_{{\max}}$={lam:.2f}")
    axes[1].set_ylim(d0 / 10, 1e3)
    axes[1].set_xlabel("t")
    axes[1].set_ylabel(r"$|\delta(t)|$")
    axes[1].set_title(rf"(b) separation ($\rho$={rho:g}, Euler $\Delta t$={dt:g})")
    axes[1].legend(fontsize=8, loc="lower right")
    axes[1].grid(True, which="both", alpha=0.3)

    plt.tight_layout()
    plt.savefig(out, dpi=150)
    plt.close(fig)
    print(f"lambda_max = {lam:.3f}")
    print(f"Saved {out}")


def main():
    rho = 28.0 * 2   # 56
    sigma = 10.0
    beta = 8.0 / 3.0
    dt = 0.01
    n_steps = 100_000
    xyz0 = np.array([0.1, 0.0, 0.0])

    result = run_euler(xyz0, sigma, rho, beta, dt, n_steps)
    t = np.arange(len(result)) * dt
    x_series = result[:, 0]
    y_series = result[:, 1]
    z_series = result[:, 2]

    from mpl_toolkits.mplot3d import Axes3D

    fig = plt.figure(figsize=(10, 5))
    ax1 = fig.add_subplot(121)
    ax1.plot(t, x_series)
    ax1.set_xlabel("t")
    ax1.set_ylabel("x")
    ax1.set_title("Lorenz attractor — x(t)")
    ax1.grid(True, alpha=0.3)

    ax3d = fig.add_subplot(122, projection="3d")
    ax3d.plot(result[:, 0], result[:, 1], result[:, 2], lw=0.3, alpha=0.8)
    ax3d.set_xlabel("x")
    ax3d.set_ylabel("y")
    ax3d.set_zlabel("z")
    ax3d.set_title("Phase space (x,y,z)")
    plt.tight_layout()
    out = Path(__file__).resolve().parent / "results" / "lorentz_attractor.png"
    plt.savefig(out, dpi=150)
    plt.close()
    print(f"Saved {out}")

    # t = 50 の状態は吸引子上にある（原点近傍の初期過渡を除く）
    plot_divergence(result[int(round(50.0 / dt))], sigma, rho, beta, dt,
                    Path(__file__).resolve().parent / "results" / "lorentz_attractor_divergence.png")


if __name__ == "__main__":
    main()
