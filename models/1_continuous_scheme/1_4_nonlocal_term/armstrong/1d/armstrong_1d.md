# Armstrong 型非局所接着モデル 1D（2 種細胞の混合・選別・包み込み）

> **原モデル**: Armstrong, Painter & Sherratt (2006)。このページはその再実装と解説です（文献は出典の節を参照）。

![armstrong_1d の代表的な出力](figures/armstrong_1d_fig12.png)

**同梱スクリプト**

| ファイル | 内容 |
|----------|------|
| [`armstrong_1d.py`](armstrong_1d.py) | engulfment ノートブック直訳（既定パラメータ） |
| [`armstrong_fig12_1d.py`](armstrong_fig12_1d.py) | **Fig. 12 パラメータの 1D 検証**（2D と比較用） |

2D 拡張は `../2d/armstrong_2d.md`。

## モデルの導出（現象論）

**Armstrong** モデルは、2 種の細胞集団 $u,v$ の **細胞間接着** を非局所フラックスとして表した連続体モデルで、細胞の混合・選別（cell sorting）・包み込み（engulfment）を再現する（Armstrong, Painter & Sherratt 2006）。

- **現象**: 2 種の細胞を混ぜると、接着強度の違いに応じて混合のまま・一方が他方を包む・完全に分離する、などの配置になる（Steinberg の差次接着仮説）。
- **仮説**: 細胞は拡散に加え、**感覚半径** $R$ 以内の細胞と接着し、その合力の向きに移動する。接着強度は同種間 $S_u,S_v$、異種間 $C$。密度が上限 $m$ に近づくと接着は飽和する（logistic 形 $g$、体積排除）。
- **保存則**: 増殖・死滅の源項はなく、拡散フラックス $-\partial_x u$ と非局所接着フラックス $u K_u$ だけで $u,v$ が運ばれる。したがって各集団の総量が保存される。

## 支配方程式

`armstrong_1d.py`（$D=1$、$m=1$）が解く方程式:

$$
\frac{\partial u}{\partial t}=\frac{\partial^2 u}{\partial x^2}-\frac{\partial}{\partial x}\bigl(u\thinspace K_u\bigr),\qquad
\frac{\partial v}{\partial t}=\frac{\partial^2 v}{\partial x^2}-\frac{\partial}{\partial x}\bigl(v\thinspace K_v\bigr)
$$

$$
g_{uu}=g_{vu}=u\Bigl(1-\frac{u+v}{m}\Bigr),\quad g_{vv}=g_{uv}=v\Bigl(1-\frac{u+v}{m}\Bigr)\quad (u+v \lt m),\qquad g=0\ (u+v\ge m)
$$

$$
F_u=S_u\thinspace g_{uu}+C\thinspace g_{uv},\qquad F_v=S_v\thinspace g_{vv}+C\thinspace g_{vu}
$$

$$
K_u(x_i)=\sum_{k=1}^{r}\bigl[F_u(x_{i+k})-F_u(x_{i-k})\bigr],\qquad r=\mathrm{round}(R/\Delta x)
$$

（$K_v$ も同型）。$K$ は感覚半径内の右側と左側の接着の差（反対称カーネル $\{1,\ldots,1,0,-1,\ldots,-1\}$、長さ $2r+1$ との畳み込み）で、連続形では $K_u\approx\frac{1}{\Delta x}\int_0^R\bigl[F_u(x+\rho)-F_u(x-\rho)\bigr]\thinspace\mathrm d\rho$ に当たる。格子和に $\Delta x$ を掛けていないため、$S_u,S_v,C$ の値は格子単位での係数である。

## 出典（原著・標準文献）

- **Mathematica（移植元）**: `ArmstrongCellSortingEngulfment.nb`
- Armstrong, N. J., Painter, K. J., & Sherratt, J. A. (2006). A continuum approach to modelling cell–cell adhesion. *Journal of Theoretical Biology*, 243(1), 98–113. <https://doi.org/10.1016/j.jtbi.2006.05.030>

## 数値計算スキーム

- **時間**: 陽的オイラー（$\Delta t=10^{-4}$）。
- **拡散・流束の発散**: 2 次中心差分。`np.roll` による **周期境界**。周期差分の流束形式なので、`armstrong_1d.py` では $\sum_i u_i$, $\sum_i v_i$ が丸め誤差の範囲で保存される（負値クリップなし）。
- **非局所項 $K$**: FFT ではなく `list_convolve_mathematica`（Mathematica `ListConvolve` 互換）による **直接和**。領域外のサンプルは **0** とみなす（**非周期**）。したがって端点付近では、拡散は周期、接着の感知は「領域外に細胞なし」という混在した境界処理になる（Mathematica ノートと同じ）。
- [`armstrong_fig12_1d.py`](armstrong_fig12_1d.py) も同じ離散化だが、各ステップで $u,v$ を `np.maximum(·, 0)` で非負にクリップする（クリップが効くと総量は厳密には保存されない）。

[`armstrong_fig12_1d.py`](armstrong_fig12_1d.py) の fig9 モードは、同じ 2 集団 Armstrong et al. (2006), “A continuum approach to modelling cell–cell adhesion,” §4.2 の logistic 形
$g_{uu}=g_{vu}=u(1-u-v),\ g_{vv}=g_{uv}=v(1-u-v)$（$u+v \lt 1$）を用い、
Fig.9 キャプションの 4 シナリオ

- A Mixing: $(S_u,S_v,C)=(25,\thinspace7.5,\thinspace22.5)$
- B Engulfment: $(250,\thinspace25,\thinspace50)$
- C Partial engulfment: $(25,\thinspace25,\thinspace12.5)$
- D Complete sorting: $(25,\thinspace7.5,\thinspace0)$

を $L=20$ 上で積分し、`t=0,5,10,500` のスナップショットで可視化する（`ARMSTRONG_FIG12_1D_MODE=fig9`）。

### Fig. 12 パラメータの 1D 検証

[`armstrong_fig12_1d.py`](armstrong_fig12_1d.py) は Fig. 12 と同じ $(S_u,S_v,C)$ を **1D 領域 $L=10$**（`dx=0.1`）で積分し、2D `armstrong_2d_fig12.png` との比較に使う。既定のスナップショットは $t=0,50,125$（`t_end=125`）。

## パラメータ一覧

### `armstrong_1d.py`

エントリ関数は `simulate_notebook_engulfment(*, seed=7)` で、引数は `seed` のみ。他の値は関数内の定数（Mathematica ノートの値）である。

| 識別子 | 記号 | 既定値 | 単位 | 意味 |
|--------|------|--------|------|------|
| `dx` | $\Delta x$ | 0.1 | — | 格子間隔 |
| `n` | — | 200 | — | 格子点数（領域長 $L=n\thinspace\Delta x=20$） |
| `dt` | $\Delta t$ | $10^{-4}$ | — | 時間刻み |
| `m` | $m$ | 1.0 | — | 密度上限（logistic $g$） |
| `sensing_radius` | $R$ | 1.0 | — | 感覚半径（格子換算 `sr` $=r=10$） |
| `su` | $S_u$ | 25 | — | $u$–$u$ 接着強度 |
| `sv` | $S_v$ | 2.5 | — | $v$–$v$ 接着強度 |
| `cuv` | $C$ | 5 | — | $u$–$v$ 接着強度 |
| `n_inner` | — | 1000 | — | 出力間の内部ステップ数（出力間隔 $0.1$） |
| `n_outer` | — | 200 | — | 出力回数（$t=0$–$20$） |
| `seed` | — | 7 | — | 初期値乱数のシード |

拡散係数は 1（コード上は係数なし）。初期条件は $u,v=0.2+0.01\times\mathcal U(0,1)$（各格子点独立）。

### `armstrong_fig12_1d.py`

`ArmstrongFig121DParams` の既定値（`fig12_1d_params()` がモード別に `t_end` 等を上書き）。

| 識別子 | 記号 | 既定値 | 単位 | 意味 |
|--------|------|--------|------|------|
| `L` | $L$ | 10（fig9 モード: 20） | — | 領域長 |
| `dx` | $\Delta x$ | 0.1 | — | 格子間隔 |
| `dt` | $\Delta t$ | $10^{-4}$ | — | 時間刻み |
| `t_end` | $T$ | 125（QUICK: 10、fig9: 500、fig9+QUICK: 50） | — | 終了時刻 |
| `m` | $m$ | 1.0 | — | 密度上限 |
| `sensing_radius` | $R$ | 1.0 | — | 感覚半径 |
| `n_inner` | — | 1000 | — | 出力間の内部ステップ数 |
| `seed` | — | 7 | — | 初期値乱数のシード |
| `snapshot_times` | — | $(0,50,125)$（QUICK: $(0,5,10)$、fig9: $(0,5,10,500)$） | — | 描画する時刻 |
| `su`, `sv`, `c` | $S_u,S_v,C$ | Fig. 12 / Fig. 9 の 4 シナリオ | — | 接着強度（Fig. 12 は 2D 版 の表、Fig. 9 は上のリスト） |

## 数理解析

非局所カーネルのフーリエ記述により線形安定性を解析しやすい場合がある。

## 出力

- `results/armstrong_1d.png`（`armstrong_1d.py`）: $t=0,5,10,20$ の $u$, $v$ プロファイル 4 枚。
- `results/armstrong_1d.gif`（`armstrong_1d.py`）: $\Delta t_{\mathrm{out}}=0.1$ ごとの全 201 フレーム。
- `results/armstrong_1d_fig12.png`（`armstrong_fig12_1d.py`）: 4 シナリオ × スナップショット時刻の $u$（青）, $v$（赤）。
- `data/armstrong_1d_fig12.csv`（`armstrong_fig12_1d.py`）: 終状態の std / mean / max。同梱の CSV は `t_end=50` の旧設定で生成されたもので、現行既定とは異なる。

## 実行

```bash
cd python/1_continuous_scheme/1_4_nonlocal_term/armstrong/1d
python3 armstrong_1d.py
python3 armstrong_fig12_1d.py
```

`armstrong_fig12_1d.py` の環境変数:

| 環境変数 | 既定 | 意味 |
|----------|------|------|
| `ARMSTRONG_FIG12_1D_QUICK` | 未設定 | `1` / `true` / `yes` で短縮（$t=10$。実行確認用で分離パターンの比較には使わない） |
| `ARMSTRONG_FIG12_1D_MODE` | `fig12` | `fig9` で論文 Fig. 9 の 1D パラメータ・$L=20$ |


## 2D pattern stock
- fig12_1dの4種のx-t plot25%ずつ. uは緑、vは赤でカラー2次元。
