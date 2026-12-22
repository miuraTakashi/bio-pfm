# 修正 Keller–Segel 1D（走化性による細胞凝集）

> **原モデル**: Keller & Segel (1970)。このページはその再実装と解説です（文献は出典の節を参照）。

![keller_segel の代表的な出力](figures/keller_segel.png)

**同梱スクリプト**: [`keller_segel.py`](keller_segel.py)

## モデルの導出（現象論）

細胞密度 $u$ の Fick 拡散と誘引物質 $v$ の勾配に沿う輸送を組み合わせる。密度依存の感度 $\chi(u)=u(u_s-u)$ により、輸送強度が密度で変わる。フラックスを $J=-d_u\partial_xu-c_0\chi(u)\partial_xv$ と定義し、$\partial_tu=-\partial_xJ$ とする。既定の $c_0=-1$ は $v$ の高い方向への輸送に対応する。

誘引物質は細胞による生成 $u$、線形分解 $-v$、拡散で変化する。周期境界では $u$ の積分量が保存される一方、$v$ は生成・分解に従う。

## 支配方程式

$$
\partial_tu=d_u\partial_{xx}u+c_0\partial_x\left[u(u_s-u)\partial_xv\right],\qquad
\partial_tv=u-v+d_v\partial_{xx}v.
$$

1D 周期領域 $[0,6.3)$。初期条件は各格子の $u,v$ に独立な `u0 + noise_amp * U(0,1)` を与える。記号・時間・密度は無次元。

## 出典（原著・標準文献）

### アトラス内の移植元

- **Mathematica（移植元の想定パス）**: `Mathematica/1_continuous_scheme/1_2_advection_term/keller_segel/血管網形成と走化性：modifiedKellerSegel.nb`（完全なアトラス配布ではこのノートと対をなす想定）

### 文献（モデルの数学的根拠）

- **Keller, E. F. & Segel, L. A.** “Initiation of slime mold aggregation viewed as an instability.” *Journal of Theoretical Biology* **26**, 399–415 (1970). <https://doi.org/10.1016/0022-5193(70)90092-5>  
  走化性と拡散を結合した古典的パラドックス系の出発点（不安定性による凝集のイメージ）。
- **Keller, E. F. & Segel, L. A.** “Model for chemotaxis.” *Journal of Theoretical Biology* **30**, 225–234 (1971). <https://doi.org/10.1016/0022-5193(71)90050-6>  
  最小化された Keller–Segel 型の連続モデル。
- **Hillen, T. & Painter, K. J.** “A user’s guide to PDE models for chemotaxis.” *Journal of Mathematical Biology* **58**, 183–217 (2009). <https://doi.org/10.1007/s00285-008-0201-3>  
  Keller–Segel 型の諸変種（体積充填・飽和感度などを含む）を体系的に整理した総説。本スクリプトの $\chi(u)=u(u_s-u)$ は、定数感度の線形化系とは異なる**非線形走化項**に属し、生物学的モチーフ（飽和・上限）と数値的安定性の両面でよく用いられる枠組みに位置づけられる。
- **Murray, J. D.** *Mathematical Biology II: Spatial Models and Biomedical Applications*（3rd ed., Springer, 2003）. <https://doi.org/10.1007/b98869> — 走化性・パターン形成を含む反応拡散・移流拡散の応用数学の標準的整理。

連続極限での線形安定解析（`dispersion_matrix` 等）は、上記の線形化 Keller–Segel 文献と同型の Fourier モード解析に相当する。

### 公開実装との類似（コード出典の注記）

本スクリプトは Mathematica ノート `modifiedKellerSegel.nb` 由来の **修正** Keller–Segel（走化感度 $\chi(u)=u(u_s-u)$）であり、下記の古典 KS ソルバを転載したものではない。1D・周期・`np.roll` によるフラックス離散化は公開実装と型が近い。

- Liu, Z. `15.KellerSegelModel.py`（定数 $\chi_0$ の古典 1D KS）: <https://github.com/Liu-Zhihang/Nonequilibrium-Field-Theories-and-Stochastic-Dynamics/blob/main/code/15.KellerSegelModel.py>

## 数値計算スキーム

陽的オイラー、周期中心差分（`np.roll`）。走化項は格子界面の密度平均 $u_{j+1/2}=(u_j+u_{j+1})/2$ で評価した感度と $v$ の差分からフラックスを作り、その差分を取る。周期和が相殺するため $u$ の質量を保つ。拡散のみの CFL に加え走化項・反応の影響にも注意し、強い走化性では時間刻み依存性を確認する。

## パラメータ一覧

`simulate_modified_keller_segel_1d()` の既定値（`main()` は引数なしで呼ぶ）。

| 識別子 | 記号 | 既定値 | 単位 | 意味 |
|---|---|---|---|---|
| `domain_size` | $L$ | 6.3 | — | 領域長 |
| `dx` | $\Delta x$ | 0.1 | — | 格子間隔（63 点） |
| `du` | $d_u$ | 0.05 | — | 細胞密度の拡散係数 |
| `dv` | $d_v$ | 1 | — | 誘引物質の拡散係数 |
| `c0` | $c_0$ | -1 | — | 走化係数 |
| `us` | $u_s$ | 2 | — | 感度 $\chi(u)$ の零点 |
| `u0` | — | 1 | — | 初期値の基準 |
| `noise_amp` | — | 0.01 | — | 初期乱数幅 |
| `dt` | $\Delta t$ | 0.001 | — | 時間刻み |
| `n_steps` | — | 20000 | — | ステップ数 |
| `record_every` | — | 50 | — | 記録間隔（ステップ） |
| `seed` | — | 42 | — | 初期乱数シード |

## 出力

- `results/keller_segel.png`: $u$ の時間発展（$x$–$t$ 図）と最終時刻の $u,v$ プロファイル。
- `results/keller_segel_dispersion.png`: 均一状態まわりの成長率（分散関係）。

## 実行

```bash
cd python/1_continuous_scheme/1_2_advection_term/keller_segel
python3 keller_segel.py
```

## 2D pattern stock
- 異なる初期値でx-t plotを100%
