# turing_1d — 1D Turing 型反応拡散（周期境界、均一状態からの周期パターン形成）

> **原モデル**: Turing (1952); Gierer & Meinhardt (1972)。このページはその再実装と解説です（文献は出典の節を参照）。

![turing_1d の代表的な出力](figures/turing_1d_numerical.png)

対応スクリプト: [`turing_1d.py`](turing_1d.py)。

2D 版は [`turing_2d.md`](../turing_2d/turing_2d.md)、領域成長版は [`turing_domain_growth.md`](../turing_domain_growth/turing_domain_growth.md)。

移植元: `1.1.2.軟骨形成とTuringパターン.nb` の **1D 静領域** 部分。

## モデルの導出（現象論）

局所反応と Fick 拡散による収支を組み合わせ、均一定常点の近傍から空間構造が成長する様子を調べる。主例は活性子 $p$ と抑制子 $q$ の多項式反応系であり、反応項は $0.6p-q-p^3$ と $1.5p-2q$。追加例は別の Gierer–Meinhardt（GM）系である。

各変数の局所収支は「拡散による輸送＋反応による生成・消滅」で与える。周期境界では拡散項の積分はゼロだが、反応があるため各変数の積分量は一般に保存されない。以下では主要多項式系と GM 系の式・出力を区別する。

## 支配方程式

$$
\frac{\partial p}{\partial t} = D_p \Delta p + f(p,q),\quad
\frac{\partial q}{\partial t} = D_q \Delta q + g(p,q),
$$

$f(p,q)=0.6p-q-p^3$, $g(p,q)=1.5p-2q$。

- **境界条件**: 周期長 1 の周期境界。
- **初期条件**: $p,q$ とも各格子点で独立な一様乱数 $[0,0.01)$（`seed=42`）。

### Gierer–Meinhardt 系（追加の数値例）

スクリプトは **別系**として、活性子 $p$、抑制子 $q$ の古典的 GM 型

$$
f_{\mathrm{GM}}(p,q)=\rho_0+\frac{\rho p^2}{q+\varepsilon}-\mu p,\qquad
g_{\mathrm{GM}}(p,q)=\sigma p^2-\nu q
$$

を同じ周期領域で積分する（係数はソース内の `GM_*` 定数）。空間一様な正の定常点 $(p^{\ast},q^{\ast})$ は

$$
0=\rho_0+\frac{\rho(p^{\ast})^2}{(\sigma/\nu)(p^{\ast})^2+\varepsilon}-\mu p^{\ast},\qquad
q^{\ast}=\frac{\sigma}{\nu}(p^{\ast})^2
$$

の正の根から求め（`scipy.optimize.brentq`）、線形安定性の $J$ は $(p^{\ast},q^{\ast})$ で評価する。分母の $\varepsilon$ は数値用の正則化。$\varepsilon=0$ の式を流用せず、この値を含めて定常点を計算する。初期条件は $(p^{\ast},q^{\ast})$ に標準偏差 0.02 の正規乱数を加えたもの（`seed=43`、$q\ge 10^{-6}$ にクリップ）。

## 出典（原著・標準文献）

- Turing, A. M. (1952). The chemical basis of morphogenesis. *Philosophical Transactions of the Royal Society of London. Series B* **237**(641), 37–72. <https://doi.org/10.1098/rstb.1952.0012>
- Gierer, A., & Meinhardt, H. (1972). A theory of biological pattern formation. *Kybernetik* **12**(1), 30–39. <https://doi.org/10.1007/BF00289234>

## 数値計算スキーム

- **空間**: 周期長 1 を $n=1/\Delta x=50$ 点で離散化し、`np.roll` による 3 点離散ラプラシアン。
- **時間**: 陽的オイラー。主系は $\Delta t=0.01$ で 1 時間単位ごとに保存し 50 単位、GM 系は $\Delta t=0.005$ で 80 単位積分する。
- **GM**: 各ステップ後に $q\ge 10^{-8}$ にクリップ。
- **解析**: $\lambda_{\max}(k)$ は $k$ を掃引して $A(k)$ の固有値から計算。$\ell_{\mathrm{num}}$ は最終 $p$ の FFT ピーク。

## パラメータ一覧

主系は `main()`（= `simulate_1d` の既定）、GM 系は `run_gierer_meinhardt_1d()` の値。いずれも無次元、周期長 1。

| 識別子 | 記号 | 既定値 | 単位 | 意味 |
|--------|------|--------|------|------|
| `dx` | $\Delta x$ | 0.02 | — | 空間刻み（主系・GM 共通） |
| `dt` | $\Delta t$ | 0.01 | — | 主系の時間刻み |
| `dp` | $D_p$ | 0.0002 | — | 主系の活性因子の拡散係数 |
| `dq` | $D_q$ | 0.01 | — | 主系の抑制因子の拡散係数 |
| `simulation_length` | — | 50 | — | 主系の積分時間（時間単位数） |
| `seed` | — | 42 | — | 主系の初期乱数シード |
| `GM_RHO0`, `GM_RHO`, `GM_MU` | $\rho_0,\rho,\mu$ | 0.025, 1.0, 1.0 | — | GM の基礎生成・自己活性化・除去 |
| `GM_SIG`, `GM_NU`, `GM_EPS` | $\sigma,\nu,\varepsilon$ | 1.0, 1.0, 0.01 | — | GM の抑制子生成・除去・正則化 |
| `GM_DP`, `GM_DQ` | $D_p,D_q$ | 0.0002, 0.015 | — | GM の拡散係数 |
| `GM_DT` | $\Delta t$ | 0.005 | — | GM の時間刻み |
| `simulation_length`（GM） | — | 80 | — | GM の積分時間 |
| `seed`（GM） | — | 43 | — | GM の初期乱数シード |

## 数理解析

### 線形安定性と初期波長推定

原点まわりのヤコビアン $J(0,0)$ の成分と拡散行列

$$
J_{11}=0.6,\quad J_{12}=-1,\quad J_{21}=1.5,\quad J_{22}=-2,\qquad D=\mathrm{diag}(D_p,D_q)
$$

を用いて

$$
A(k)=J-k^2D,\qquad
\lambda_{\max}(k)=\max_i \mathrm{Re}\thinspace \lambda_i(A(k))
$$

を掃引し、最不安定モード $k_{\ast}$ と初期波長

$$
\ell_{\ast}=\frac{2\pi}{k_{\ast}}
$$

を推定する。コードでは最終 $p(x)$ の FFT から得る支配的波長 $\ell_{\mathrm{num}}$ も併記する。

**GM 図**では $J$ を $(p^{\ast},q^{\ast})$ におけるヤコビアンに取り替えた同じ $\lambda_{\max}(k)$ を用いる。

## 出力

- `results/turing_1d_numerical.png`
  - 最終プロファイル $p,q$（タイトルに $\ell_{\ast}$, $\ell_{\mathrm{num}}$）
  - $p,q$ のカイモグラフ
- `results/turing_1d_analysis.png`
  - $\lambda_{\max}(k)$ と $k_{\ast}$, $k_{\mathrm{num}}$
- `results/turing_1d_numerical_gierer_meinhardt.png` / `results/turing_1d_analysis_gierer_meinhardt.png` — 上記 GM 反応項・均一解まわりの線形解析

## 実行

```bash
cd python/1_continuous_scheme/1_1_diffusion_term/turing/turing_1d
python3 turing_1d.py
```

環境変数は読まない。

## 2D pattern stock
- x-t plotを二次項 $Q=1.2, 0, -1.2$ で異なるシードで33%ずつ
