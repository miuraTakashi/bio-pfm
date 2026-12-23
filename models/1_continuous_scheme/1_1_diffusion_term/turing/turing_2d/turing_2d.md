# turing_2d — 2D Turing 型反応拡散（周期境界、縞・斑点パターンと二次項 $q u^2$ による対称性の破れ）

> **原モデル**: Turing (1952); Gierer & Meinhardt (1972)。このページはその再実装と解説です（文献は出典の節を参照）。

![turing_2d の代表的な出力](figures/turing_2d__q-0p8__dp-0p0002__dq-0p01__field-u__case-quadratic-0p8.png)

対応スクリプト: [`turing_2d.py`](turing_2d.py)。

1D 版は [`turing_1d.md`](../turing_1d/turing_1d.md)、3D 版は [`turing_3d.md`](../turing_3d/turing_3d.md)。

移植元: `1.1.2.軟骨形成とTuringパターン.nb` の **2D 静領域** を拡張。

## モデルの導出（現象論）

1D と同様、**局所反応＋異方性のない Fick 拡散** から 2 次元反応拡散系が得られる。

- **現象**: 均一場から 2D チューリングパターン（斑点・迷路・縞）。
- **仮説**: 短程活性化・長程抑制を 2 化学種の拡散係数差で表現。
- 質量保存から $\partial_t \mathbf{u} = \mathbf{f}(\mathbf{u}) + D\nabla^2 \mathbf{u}$ が次節の形になる。

## 支配方程式

$$
\frac{\partial u}{\partial t} = D_u \Delta u + f(u,v),\qquad
\frac{\partial v}{\partial t} = D_v \Delta v + g(u,v),
$$

$$
f(u,v) = 0.6\thinspace u - v + q\thinspace u^2 - u^3,\qquad
g(u,v) = 1.5\thinspace u - 2\thinspace v.
$$

$q$ は二乗項の係数（スカラー）。スクリプトでは $q = 0, 0.8, -0.8$ の三場合を同じ乱数初期条件で数値積分する。抑制因子の場は $v$（パラメータ $q$ と混同しない）。

- **境界条件**: 単位正方形 $[0,1]^2$ の周期境界。
- **初期条件**: $u,v$ とも各格子点で独立な一様乱数 $[-0.1,0.1)$（`seed=42`、$q$ スイープも同じ乱数）。

数値図の 1 行目（stripe 型）は $q=0$ と同型の $f = 0.6u - v - u^3$ を使用し、$t=0,100,200$ の 3 枚を並べる（2 行目の 3 列と対応）。

### Gierer–Meinhardt 系（追加の 2D 数値例）

別系として、活性 $u$、抑制 $v$ に対し

$$
f_{\mathrm{GM}}(u,v)=\rho_0+\frac{\rho\thinspace u^2}{v+\varepsilon}-\mu u,\qquad
g_{\mathrm{GM}}(u,v)=\sigma u^2-\nu v
$$

を **半陰式 FFT**（既存の stripe ケースと同じ離散化）で $T=200$ まで積分する。初期条件は均一定常点 $(u^{\ast},v^{\ast})$ に標準偏差 0.02 の正規乱数を加えたもの（`seed=44`、$v\ge 10^{-6}$ にクリップ）。均一正の定常点 $(u^{\ast},v^{\ast})$ は turing_1d の $(p^{\ast},q^{\ast})$ と同じ解析式で与えられ、$(u^{\ast},v^{\ast})$ における $J$ から $\lambda_{\max}(k)$ を別図に保存する（係数は `turing_2d.py` の `GM_*`）。

## 出典（原著・標準文献）

- Turing, A. M. (1952). The chemical basis of morphogenesis. *Philosophical Transactions of the Royal Society of London. Series B* **237**(641), 37–72. <https://doi.org/10.1098/rstb.1952.0012>
- Gierer, A., & Meinhardt, H. (1972). A theory of biological pattern formation. *Kybernetik* **12**(1), 30–39. <https://doi.org/10.1007/BF00289234>
## 数値計算スキーム

- **時間**: 半陰式（反応を陽的オイラー、拡散を後退オイラーで陰的）。積分の実時間は $T=200$ に統一（`simulate_2d`・`q` スイープ・GM とも `dt=0.1`、`n_steps=2000`）。
- **空間**: $64\times64$ 格子（$\Delta x=1/64$）。陰的拡散は 5 点ラプラシアンの行列 $I-\Delta t D\Delta_h$ を周期畳み込みカーネルとして作り、その FFT の逆数を掛けて解く（`build_implicit_kernel_2d`）。
- **GM**: 各ステップ後に $v\ge 10^{-8}$ にクリップ。
- **解析**: $\lambda_{\max}(k)$ は $k$ を掃引して $A(k)$ の固有値から計算。$k_{\mathrm{spec}}$ は最終場の等方平均パワースペクトルのピーク。

## パラメータ一覧

`main()` の値（`simulate_2d` / `simulate_with_q_quad` / `simulate_2d_gm` の関数既定と同じ）。

| 識別子 | 記号 | 既定値 | 単位 | 意味 |
|--------|------|--------|------|------|
| `grid_size` | $N$ | 64 | — | 一辺の格子数（領域 $[0,1]^2$、$\Delta x=1/N$） |
| `dt` | $\Delta t$ | 0.1 | — | 時間刻み |
| `t_end` (`T_final`) | $T$ | 200.0 | — | 積分の実時間 |
| `dp` | $D_u$ | 0.0002 | — | 活性因子 $u$ の拡散係数 |
| `dq` | $D_v$ | 0.01 | — | 抑制因子 $v$ の拡散係数 |
| `q_values` | $q$ | 0, 0.8, −0.8 | — | 二乗項係数のスイープ |
| `seed` | — | 42 | — | 主系の初期乱数シード |
| `GM_RHO0`, `GM_RHO`, `GM_MU` | $\rho_0,\rho,\mu$ | 0.025, 1.0, 1.0 | — | GM の基礎生成・自己活性化・除去 |
| `GM_SIG`, `GM_NU`, `GM_EPS` | $\sigma,\nu,\varepsilon$ | 1.0, 1.0, 0.01 | — | GM の抑制子生成・除去・正則化 |
| `GM_DU`, `GM_DV` | $D_u,D_v$ | 0.0002, 0.015 | — | GM の拡散係数 |
| `seed`（GM） | — | 44 | — | GM の初期乱数シード |

## 数理解析

空間一様な原点 $(u,v)=(0,0)$ では $q u^2$ は二次以上なので、反応項のヤコビアンは **q に依らない**:

$$
J_{11}=0.6,\quad J_{12}=-1,\quad J_{21}=1.5,\quad J_{22}=-2.
$$

固有値はコードで `numpy.linalg.eigvals` により計算し、図のタイトルに表示する。

さらに拡散を含む線形化として

$$
A(k)=J-k^2D,\qquad D=\mathrm{diag}(D_u,D_v)
$$

を用い、

$$
\lambda_{\max}(k)=\max_i \mathrm{Re}\thinspace \lambda_i(A(k))
$$

から最不安定波数 $k_{\ast}$ と初期波長 $\ell_{\ast}=2\pi/k_{\ast}$ を推定する。実装では最終 2D 場（`q=0` ケース）の等方平均パワースペクトルから支配的波数 $k_{\mathrm{spec}}$ も算出し、理論値と併記する。

## 出力

- `results/turing_2d_numerical.png`
  - 1 行目: `q=0`（stripe 型）の $t=0,100,200$
  - 2 行目: $q=0,0.8,-0.8$ の最終 $u$
- `results/turing_2d_analysis.png`
  - $\lambda_{\max}(k)$ と $k_{\ast}$, $k_{\mathrm{spec}}$（理論/数値の初期波長比較）
- `results/turing_2d_numerical_gierer_meinhardt.png` — GM の $u$ を $t=0,100,200$ で表示
- `results/turing_2d_analysis_gierer_meinhardt.png` — $(u^{\ast},v^{\ast})$ における $J$ と $k_{\mathrm{spec}}$

## 実行

```bash
cd python/1_continuous_scheme/1_1_diffusion_term/turing/turing_2d
python3 turing_2d.py
```

環境変数は読まない。
