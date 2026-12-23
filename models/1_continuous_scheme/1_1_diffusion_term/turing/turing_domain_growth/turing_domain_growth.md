# turing_domain_growth — 1D Turing 型反応拡散の領域成長（Neumann 境界、成長中の波長変化）

> **原モデル**: Turing (1952); Gierer & Meinhardt (1972); Kondo & Asai (1995)。このページはその再実装と解説です（文献は出典の節を参照）。

![turing_domain_growth の代表的な出力](figures/turing_domain_growth_numerical.png)

対応スクリプト: [`turing_domain_growth.py`](turing_domain_growth.py)。静領域版は [`turing_1d.md`](../turing_1d/turing_1d.md)。

移植元: `1.1.2.軟骨形成とTuringパターン.nb` の **1D 領域成長** 部分。

## モデルの導出（現象論）

胚発生では **領域の成長** と **パターン形成** が同時に起こる。

- **仮説**: 反応拡散は固定則、領域長 $L(t)$ は所与の成長則（線形）で一様に伸びる。
- **近似**: 成長は一様な幾何学的伸長として扱い、伸長による希釈（移流・希釈項）は省略。パターンは Turing 型 RD。
- 細胞（格子点）に固定した座標で見ると、伸長は格子間隔の増加、すなわち実効拡散係数の減少 $D/L(t)^2$ として現れ、次節の成長付き RD 問題になる。

## 支配方程式

格子点に固定した座標 $\xi\in[0,1]$（物理座標 $x=L(t)\xi$）で

$$
\frac{\partial p}{\partial t}=\frac{D_p}{L(t)^2}\frac{\partial^2 p}{\partial \xi^2}+f(p,q),\qquad
\frac{\partial q}{\partial t}=\frac{D_q}{L(t)^2}\frac{\partial^2 q}{\partial \xi^2}+g(p,q),
$$

$$
f(p,q)=0.6p-q+1.2p^2-p^3,\qquad g(p,q)=1.5p-2q,
$$

$$
L(t)=L_0+(L_1-L_0)\thinspace\frac{t}{T}.
$$

- 成長による希釈項は含まない（実装は格子間隔 $\Delta x(t)=L(t)/n$ を増やすだけ）。
- **境界条件**: 両端ゼロフラックス（Neumann）。
- **初期条件**: $p,q$ とも各格子点で独立な一様乱数 $[0,0.1)$（`seed=42`）。
- $L_0$=`original_domain_size`=1、$L_1$=`final_domain_size`=8、$T$=`simulation_length`=600。

## 出典（原著・標準文献）

- Turing, A. M. (1952). The chemical basis of morphogenesis. *Philosophical Transactions of the Royal Society of London. Series B* **237**(641), 37–72. <https://doi.org/10.1098/rstb.1952.0012>
- Gierer, A., & Meinhardt, H. (1972). A theory of biological pattern formation. *Kybernetik* **12**(1), 30–39. <https://doi.org/10.1007/BF00289234>
- Kondo, S., & Asai, R. (1995). A reaction-diffusion wave on the skin of the marine angelfish *Pomacanthus*. *Nature* **376**(6543), 765–768. <https://doi.org/10.1038/376765a0>
- Miura, T., & Maini, P. K. (2004). Speed of pattern appearance in reaction-diffusion models: Implications in the pattern formation of limb bud mesenchyme cells. *Bulletin of Mathematical Biology* **66**(4), 627–649. <https://doi.org/10.1016/j.bulm.2003.09.009>

## 数値計算スキーム

- **空間**: $n=L_0/\Delta x_0=50$ 点。`diffusion_neumann` は前進・後退差分の和で、端点の外向き差分を 0 にして Neumann 境界を表す。
- **時間**: 陽的オイラー。各ステップで $\Delta x$ を $(L_1-L_0)\Delta t/(nT)$ だけ増やし、拡散項を $D/\Delta x^2$ で評価する（最終 $\Delta x=0.16$）。
- 1 時間単位（$1/\Delta t=400$ ステップ）ごとにスナップショット。

## パラメータ一覧

`main()` の値（環境変数で上書き可。`simulate_domain_growth` の関数既定も同じ）。

| 識別子 | 記号 | 既定値 | 単位 | 意味 |
|--------|------|--------|------|------|
| `dx0` | $\Delta x_0$ | 0.02 | — | 初期格子間隔 |
| `dt` | $\Delta t$ | 0.0025 | — | 時間刻み（拡散 4 倍に合わせ旧 0.01 の 1/4） |
| `dp` | $D_p$ | 0.0008 | — | 活性因子の拡散係数（旧 0.0002 の 4 倍） |
| `dq` | $D_q$ | 0.04 | — | 抑制因子の拡散係数（旧 0.01 の 4 倍） |
| `simulation_length` | $T$ | 600 | — | 積分時間（時間単位数）。実行時間は概ねこれに比例 |
| `original_domain_size` | $L_0$ | 1.0 | — | 初期領域長 |
| `final_domain_size` | $L_1$ | 8.0 | — | 最終領域長（$\Delta x$ が約 8 倍に） |
| `seed` | — | 42 | — | 初期乱数シード |
| `diff_scales` | $s$ | 0.5, 1.0, 2.0 | — | 解析図で重ねる拡散係数の倍率（1.0 は常に含める） |

## 数理解析

### 線形安定性と波長比較

原点近傍のヤコビアン

$$
J_{11}=0.6,\quad J_{12}=-1,\quad J_{21}=1.5,\quad J_{22}=-2,\qquad D=\mathrm{diag}(D_p,D_q)
$$

から

$$
A(k)=J-k^2D,\qquad
\lambda_{\max}(k)=\max_i \mathrm{Re}\thinspace \lambda_i(A(k))
$$

を計算し、最不安定波数 $k_{\ast}$ と理論波長 $\ell_{\ast}=2\pi/k_{\ast}$ を推定する。

さらに各時刻の数値場 $p(x,t)$ に対して 1D FFT から支配的波長 $\ell_{\mathrm{num}}(t)$ を推定し、数値図のプロファイル題に表示する（$\ell_{\ast}$ との時系列比較プロットは作らない）。解析図は、拡散係数を一様に $s$ 倍したときの $\lambda_{\max}(k)$ を重ね描きし、$k_{\ast}\propto s^{-1/2}$ のずれを示す。

## 出力

- `results/turing_domain_growth_numerical.png`
  - `p` のカイモグラフ
  - $t=0,\thickspace T/2,\thickspace T$ のプロファイル（各タイトルに $\ell_{\mathrm{num}}$）
- `results/turing_domain_growth_analysis.png`
  - 拡散係数の倍率 $s$ ごとの線形安定性曲線 $\lambda_{\max}(k)$ と各 $k_{\ast}$（1 パネル）

## 実行

```bash
cd python/1_continuous_scheme/1_1_diffusion_term/turing/turing_domain_growth
python3 turing_domain_growth.py
```

| 環境変数 | 既定 | 意味 |
|----------|------|------|
| `TURING_DOMAIN_GROWTH_LENGTH` | 600 | `simulation_length`（短縮用） |
| `TURING_DOMAIN_GROWTH_FINAL_SIZE` | 8.0 | `final_domain_size` |
| `TURING_DOMAIN_GROWTH_DP` | 0.0008 | `dp` |
| `TURING_DOMAIN_GROWTH_DQ` | 0.04 | `dq` |
| `TURING_DOMAIN_GROWTH_DT` | 0.0025 | `dt` |
| `TURING_DOMAIN_GROWTH_DIFFUSION_SCALES` | `0.5,1.0,2.0` | 解析図の拡散倍率 $s$（カンマ区切り） |

## 2D pattern stock
- 二次項 $Q=1.2, 0, -1.2$ の3点で33%ずつ
