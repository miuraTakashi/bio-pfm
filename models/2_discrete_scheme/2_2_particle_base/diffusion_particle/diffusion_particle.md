# ブラウン運動粒子（2D ランダムウォーク・拡散）

> **原モデル**: Einstein (1905)。このページはその再実装と解説です（文献は出典の節を参照）。

![diffusion_particle の代表的な出力](figures/diffusion_particle.png)

対応スクリプト: [`diffusion_particle.py`](diffusion_particle.py)。移植元: `Mathematica/2_discrete_scheme/2_2_particle_base/diffusion_particle/DiffusionVisual.nb`。

200 個の独立粒子を $(0.5,0.5)$ から一様乱数増分で動かし、軌跡と平均二乗変位（MSD）の時間比例を示す。境界はなし（自由空間）。

## モデルの導出（現象論）

**Brown 粒子** のランダムウォークは、Fick 拡散の粒子実装。

- **仮説**: 各粒子が独立に、平均 0・有限分散のランダム変位を各ステップで受ける（相互作用なし）。
- **保存則**: 粒子数保存；中心極限定理により多ステップ後の変位はガウス分布に近づき、密度の連続極限で $\partial_t u = D\nabla^2 u$ に従う。
- 次節は Monte Carlo 拡散の離散モデル。

## 離散モデル

各粒子の位置 $\mathbf{p}$ について（$t$ はステップ数）

$$
\mathbf{p}_{t+1} = \mathbf{p}_t + s\thinspace\mathbf{U}_t,\quad U_{t,i} \sim \mathrm{Uniform}(-1,1)\ (i=x,y).
$$

各成分の 1 ステップ分散は $s^2\thinspace\mathrm{Var}(U)=s^2/3$。連続拡散の $\mathrm{Var}=2D\Delta t$（成分ごと）と対応させると、$\Delta t=1$ ステップで実効拡散係数は $D = s^2/6$。初期位置は全粒子 $(0.5,0.5)$。

## 出典（原著・標準文献）

- Einstein, A. (1905). Über die von der molekularkinetischen Theorie der Wärme geforderte Bewegung von in ruhenden Flüssigkeiten suspendierten Teilchen. *Annalen der Physik*, 322(8), 549–560. <https://doi.org/10.1002/andp.19053220806>
- 教科書的整理: Risken, H. (1996). *The Fokker–Planck Equation: Methods of Solution and Applications* (2nd ed.). Springer. <https://doi.org/10.1007/978-3-642-61544-3>

## 数値計算スキーム

- 時間: 離散時間の独立増分（ドリフト項なし。Euler–Maruyama のガウス増分の代わりに一様乱数増分を使う版）。
- 空間: 連続座標の粒子更新。境界なし。
- 乱数: `numpy.random.default_rng(seed)`。

## パラメータ一覧

| 識別子 | 記号 | 既定値 | 単位 | 意味 |
|--------|------|--------|------|------|
| `n_particles` | $N$ | 200 | — | 粒子数 |
| `n_steps` | — | 500 | — | ステップ数 |
| `step_size` | $s$ | 0.02 | — | 増分スケール（増分は $s\thinspace\mathrm{Uniform}(-1,1)$） |
| `seed` | — | 42 | — | RNG シード |

## 数理解析

- 平均二乗変位は $\langle |\mathbf{p}_t-\mathbf{p}_0|^2\rangle = 2\cdot (s^2/3)\thinspace t = 4Dt$（2 次元、$D=s^2/6$）。
- 出力図右パネルはアンサンブル平均 MSD と参照直線 $2s^2t/3$ を比較する。

## 出力

- `results/diffusion_particle.png` — 左: 全粒子軌跡（x-y、始点黒・終点赤）、右: 平均 MSD と参照直線。

## 実行

```bash
cd python/2_discrete_scheme/2_2_particle_base/diffusion_particle
python3 diffusion_particle.py
```
