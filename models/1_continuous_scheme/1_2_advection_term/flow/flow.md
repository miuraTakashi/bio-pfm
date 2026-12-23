# 2D 非圧縮流（MAC スタガード格子、障害物まわりの圧力駆動流）

> **原モデル**: Navier–Stokes equations; scheme after Harlow & Welch (1965) and Chorin (1968)。このページはその再実装と解説です（文献は出典の節を参照）。

![flow の代表的な出力](figures/flow.png)

対応スクリプト: [`flow.py`](flow.py)。

## モデルの導出（現象論）

- **現象**: 粘性が優勢な低 Reynolds 数流れで、圧力差により流体が移動する。
- **仮説**: 非圧縮（$\nabla\cdot\mathbf{u}=0$）、密度一定、ニュートン流体。
- **境界**: 上下壁は no-slip、左（上流）/右（下流）は定圧境界（左右境界上の接線速度 $v$ も 0 に固定）。
- **障害物**: [`masks/maskS.raw`](masks/maskS.raw)（ImageJ raw, uint8）を固体マスクとして使い、流速 0（no-flow）を課す。

## フォルダ構成

```
flow/
  flow.py                          # 本番シミュレーション
  verify_pipe_poiseuille.py        # Poiseuille 検証
  flow.md
  results/
    flow.png                         # 出力（障害物付き流れ）
    flow_pipe_poiseuille_verification.png # 出力（検証用）
  masks/
    maskS.raw                      # 障害物マスク（既定）
    pipe.raw                       # 上壁のみ（検証用）
```

## 支配方程式

非圧縮 Navier–Stokes を MAC 法（圧力投影法）で離散化:

$$
\frac{\partial \mathbf{u}}{\partial t}
+ (\mathbf{u}\cdot\nabla)\mathbf{u}
= -\frac{1}{\rho}\nabla p + \nu \nabla^2 \mathbf{u},
\qquad
\nabla\cdot\mathbf{u}=0.
$$

本実装は **粘性優位** を重視し、既定では移流項を省いた Stokes 極限に近い更新:

$$
\mathbf{u}^{\ast} = \mathbf{u}^{n} + \Delta t\thinspace\nu \nabla^2\mathbf{u}^{n},
\qquad
\nabla^2 p = \frac{\rho}{\Delta t}\nabla\cdot\mathbf{u}^{\ast},
\qquad
\mathbf{u}^{n+1} = \mathbf{u}^{\ast} - \frac{\Delta t}{\rho}\nabla p.
$$

## 出典（原著・標準文献）

- Harlow, F. H., & Welch, J. E. (1965). Numerical calculation of time-dependent viscous incompressible flow of fluid with free surface. *Physics of Fluids*, 8(12), 2182–2189. <https://doi.org/10.1063/1.1761178>（MAC スタガード格子）
- Chorin, A. J. (1968). Numerical solution of the Navier–Stokes equations. *Mathematics of Computation*, 22(104), 745–762. <https://doi.org/10.1090/S0025-5718-1968-0242392-2>（圧力投影）

### 公開実装との類似（コード出典の注記）

本スクリプトは障害物マスク付き MAC 格子の独自実装であり、下記のソースを転載したものではない。関数名 `pressure_poisson` と Jacobi 反復による圧力 Poisson は、教育用 2D Navier–Stokes コードで頻出するため明示する。

- Barba, L. A., & Forsyth, G. F. (2018). CFD Python: the 12 steps to Navier–Stokes equations. *JOSE*, **1**, 21. <https://doi.org/10.21105/jose.00021> — 実装: <https://github.com/barbagroup/CFDPython>（Step 11/12 の `pressure_poisson`。本実装は lid-driven cavity ではなく、マスク付き定圧流路）

## 数値計算スキーム

- **格子**: 既定 128×128 セル。圧力はセル中心、速度はスタガード配置（`u`: x-face, `v`: y-face）。
- **時間**: 陽的オイラーの分数ステップ。粘性項のみで $\mathbf{u}^{\ast}$ を作り（移流項は省略）、圧力 Poisson を解いて投影する。時間刻みは粘性安定条件 $\Delta t=0.2\thinspace\min(\Delta x,\Delta y)^2/\nu$。
- **Poisson**: Jacobi 反復（`pressure_poisson`）。左右は Dirichlet（`p_left`, `p_right`、境界 u-face は半セルの片側差分）、上下は Neumann（$\partial p/\partial n=0$）。反復は最大 `poisson_iter` 回、更新量の最大値が $10^{-7}$ 未満で打ち切り。前ステップの $p$ を初期値に使う。
- **速度境界**（`apply_velocity_bc`）: 上下壁で $u=v=0$（no-slip）、左右境界上の接線速度 $v=0$。法線速度 $u$ は左右境界で圧力差から決まる。
- **固体境界（mask）**: 固体セルに接する速度面を非活性として 0 に固定し、固体セルの圧力は 0。マスクは ImageJ raw（uint8）を読み、サイズが合わなければ最近傍で `nx×ny` にリサイズ。既定では 127 より大きい画素を固体とする。

## パラメータ一覧

`run_simulation()` の引数既定値。`main()` は下記の環境変数（[実行](#実行)）から値を読む。

| 識別子 | 記号 | 既定値 | 単位 | 意味 |
|--------|------|--------|------|------|
| `nx`, `ny` | $N_x$, $N_y$ | 128, 128 | — | 格子数 |
| `lx`, `ly` | $L_x$, $L_y$ | $10^{-3}$, $10^{-3}$ | m | 流路長・流路高さ（1 mm） |
| `rho` | $\rho$ | 998 | kg/m³ | 密度（水、20 °C 付近） |
| `mu`（`FlowParams`） | $\mu$ | $1.002\times10^{-3}$ | Pa·s | 粘度 |
| `nu` | $\nu=\mu/\rho$ | $\approx 1.004\times10^{-6}$ | m²/s | 動粘性係数 |
| `p_left` | $p_{\mathrm{left}}$ | $\Delta p\approx 1333.22$ | Pa | 左境界圧力（10 mmHg、ゲージ圧） |
| `p_right` | $p_{\mathrm{right}}$ | 0 | Pa | 右境界圧力 |
| `n_steps` | — | 50000 | — | 時間ステップ数 |
| `poisson_iter` | — | 350 | — | 圧力 Poisson の最大反復回数 |
| `print_every` | — | 25 | — | 進捗表示間隔（ステップ） |
| `mask_name` | — | `masks/maskS.raw` | — | 障害物マスク（`flow/` からの相対パス） |

## 出力

- `results/flow.png`: 速度大きさ、圧力、ベクトル場、流線場（`flow.py`）。
- `results/flow_pipe_poiseuille_verification.png`: `masks/pipe.raw` での速度場、$x$ 中央断面の速度プロファイルと平面 Poiseuille 解析解の比較、正規化形状誤差（`verify_pipe_poiseuille.py`）。

実行中は `[flow] ...` 行で進捗（% / 残り時間見積り / 発散ノルム）を標準出力に表示する。

## 実行

```bash
cd python/1_continuous_scheme/1_2_advection_term/flow
python3 flow.py
```

Poiseuille 検証:

```bash
cd python/1_continuous_scheme/1_2_advection_term/flow
python3 verify_pipe_poiseuille.py
```

| 環境変数 | 既定 | 意味 |
|----------|------|------|
| `FLOW_NX`, `FLOW_NY` | `128`, `128` | 格子数 |
| `FLOW_LX`, `FLOW_LY` | `1e-3`, `1e-3` | ドメインサイズ [m] |
| `FLOW_RHO` | `998` | 密度 [kg/m³] |
| `FLOW_MU` | `1.002e-3` | 粘度 [Pa·s] |
| `FLOW_DP` | `1333.22` | 圧力差 [Pa]（10 mmHg） |
| `FLOW_P_RIGHT` | `0` | 右境界圧力 [Pa] |
| `FLOW_P_LEFT` | `FLOW_P_RIGHT + FLOW_DP` | 左境界圧力 [Pa] |
| `FLOW_N_STEPS` | `50000` | 時間ステップ数（両スクリプト） |
| `FLOW_POISSON_ITER` | `350`（`verify_pipe_poiseuille.py` では `800`） | 圧力 Poisson 最大反復回数 |
| `FLOW_MASK_NAME` | `masks/maskS.raw` | 使用するマスクファイル（`flow/` からの相対パス。検証スクリプトは常に `masks/pipe.raw`） |
| `FLOW_MASK_SOLID_IS_DARK` | `0` | `1`: 暗画素（$\lt 128$）を固体扱い |
| `FLOW_PRINT_EVERY` | `25` | 進捗表示間隔（`flow.py` のみ。検証は `n_steps // 10`） |


## 2D pattern stock
- 流線表示、圧力表示を50%ずつ

