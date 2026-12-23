# turing_3d — 3D Turing パターン（周期箱、FHN・Brusselator・Gray–Scott のラメラ・gyroid・BCC/FCC; Shoji et al. 2007）

> **原モデル**: Turing (1952); 3D patterns after Shoji et al. (2007)。このページはその再実装と解説です（文献は出典の節を参照）。

対応スクリプト: [`turing_3d.py`](turing_3d.py)（幾何プライマ図は [`turing_3d_geometry_primer.py`](turing_3d_geometry_primer.py)）。原著は下記「出典」の Shoji et al. (2007)。

3 次元周期箱上で **FitzHugh–Nagumo**・**Brusselator**・**Gray–Scott** の 2 成分反応–拡散を数値積分し、ラメラ・gyroid・BCC/FCC などの定常 Turing 構造を再現する（[`turing_2d`](../turing_2d/turing_2d.md) と同型の **半陰式 FFT**）。

## モデルの導出（現象論）

3 次元領域でも **反応＋ラプラス拡散** の同型式が成り立つ。

- **現象**: 体積内の定常・時間発展パターン（ラメラ、ギロイド等の曲面）。
- **仮説**: 均質な等方拡散、体積反応のみ（流れ・成長なし）。
- 3D ラプラシアン $\nabla^2$ を加えた次節の系は、Turing 機構の 3D 拡張。

## 支配方程式

**FHN** (Sec. II)

$$
\frac{\partial u}{\partial t} = D_u \nabla^2 u + u - u^3 - v,\qquad
\frac{\partial v}{\partial t} = D_v \nabla^2 v + \gamma(u - \alpha v - \beta).
$$

**Brusselator** (Sec. III, near threshold)

$$
\frac{\partial u}{\partial t} = D_u \nabla^2 u + A - (B+1)u + u^2 v,\qquad
\frac{\partial v}{\partial t} = D_v \nabla^2 v + B u - u^2 v.
$$

**Gray–Scott** (Sec. IV)

$$
\frac{\partial u}{\partial t} = D_u \nabla^2 u - u v^2 + F(1-u),\qquad
\frac{\partial v}{\partial t} = D_v \nabla^2 v + u v^2 - (F+K)v.
$$

境界条件はいずれも一辺 $L$ の立方体の周期境界。初期条件は「数値計算スキーム」の表を参照。

## 出典（原著・標準文献）

- Shoji, H., Yamada, K., Ueyama, D., & Ohta, T. (2007). Turing patterns in three dimensions. *Physical Review E* **75**(4), 046212. <https://doi.org/10.1103/PhysRevE.75.046212>
- 2D 版の反応拡散と半陰式 FFT は [`turing_2d.md`](../turing_2d/turing_2d.md)、等値面 GIF の作り方は [`swift_hohenberg_3d.md`](../../../1_3_biharmonic_term/swift_hohenberg/swift_hohenberg_3d/swift_hohenberg_3d.md) と同型。

## 数値計算スキーム

| 項目 | 内容 |
|------|------|
| 拡散 | 6 近傍ラプラシアンの $(I-\Delta t D\nabla_h^2)^{-1}$ を FFT で適用（`build_implicit_kernel_3d`、陰的） |
| 反応 | **陽的**オイラー（IMEX） |
| 境界 | 周期 |
| 初期条件 | FHN/Brusselator: 均一定常解 + 標準偏差 0.02 の正規乱数；Gray–Scott: $u=1,v=0$ に中央 $10^3$ セルの立方体シード（$u\approx0.5$, $v\approx0.25$、原著 Sec. IV） |
| 時間刻み | 既定 `dt = 0.1`（原著は Eyre 型ソルバで `δt = 0.2`）、12000 ステップ |
| ノイズ | `TURING_3D_NOISE` $=\sigma\gt 0$ のとき各ステップ後に $u,v$ へ $\sigma\thinspace(\xi-1/2)$（$\xi$ は一様乱数）を加える |

## パラメータ一覧

各モデルの dataclass 既定値（`FHN3DParams` / `Brusselator3DParams` / `GrayScott3DParams`）。ギャラリーでは下の「ケース」表の値で上書きする。共通: `n`$=N=32$（格子数/辺、`TURING_3D_QUICK=1` で 24）、`dt`$=0.1$、`n_steps`$=12000$（quick で 2500）、`noise_sigma`$=0$。長さ・時間は原著と同じ無次元。

| 識別子 | 記号 | 既定値 | 単位 | 意味 |
|--------|------|--------|------|------|
| `FHN3DParams.Du`, `Dv` | $D_u,D_v$ | 5e-5, 5e-3 | — | FHN の拡散係数 |
| `FHN3DParams.alpha`, `gamma` | $\alpha,\gamma$ | 0.5, 26.0 | — | FHN の反応係数 |
| `FHN3DParams.beta` | $\beta$ | 0.04 | — | FHN の閾値（ケースで 0.04–0.09） |
| `FHN3DParams.L` | $L$ | 0.17 | — | FHN の箱の一辺 |
| `Brusselator3DParams.Du`, `Dv` | $D_u,D_v$ | 2e-4, 1.6e-3 | — | Brusselator の拡散係数 |
| `Brusselator3DParams.A`, `B` | $A,B$ | 2.7, 4.0 | — | Brusselator の反応係数（$B$ はしきい値近傍） |
| `Brusselator3DParams.L` | $L$ | 0.124 | — | Brusselator の箱の一辺 |
| `GrayScott3DParams.Du`, `Dv` | $D_u,D_v$ | 2e-4, 1e-4 | — | Gray–Scott の拡散係数 |
| `GrayScott3DParams.F`, `K` | $F,K$ | 0.03, 0.062 | — | Gray–Scott の供給率・除去率 |
| `GrayScott3DParams.L` | $L$ | 1.10 | — | Gray–Scott の箱の一辺 |
| `GrayScott3DParams.seed_box_cells` | — | 10 | — | 中央シード立方体の一辺（セル数） |

### ギャラリーのケース（フル実行）

| モデル | ケース（`surface_slug`） | 値 |
|--------|--------------------------|----|
| FHN | lamella / double_gyroid / perforated_lamella / Fddd / bcc / fcc | $(L,\beta)=(0.18,0.08)$, $(0.17,0.04)$, $(0.20,0.045)$, $(0.176,0.04)$, $(0.198,0.09)$, $(0.128,0.09)$ |
| Brusselator | lamella / single_gyroid / single_diamond / double_gyroid / Fddd | $(L,B)=(0.208,3.90)$, $(0.124,4.0)$, $(0.160,4.0)$, $(0.128,4.0)$, $(0.124,4.0)$ |
| Gray–Scott | double_gyroid / Fddd / perforated_lamella / hexagonal | $(L,F)=(1.10,0.03)$, $(1.05,0.036)$, $(1.08,0.038)$, $(1.12,0.040)$ |

`TURING_3D_QUICK=1` では各モデル 2–3 ケースに絞る。

### 注意（原著との差）

原著は系サイズ $L$ とセル幅 $\delta x$ を系統的にスキャンして最適な周期を選んでいる。本デモは表に示した代表 $(L,\beta)$ または $(L,B,F)$ の一点計算であり、**同じパラメータでも $L$ やシードで別構造（BCC vs FCC など）が出る**ことがある（原著 Fig. 1 参照）。

## 数理解析

解析図（`*_analysis.png`）は均一定常解での $\lambda_{\max}(k)=\max_i\mathrm{Re}\thinspace\lambda_i(J-k^2 D)$ と最不安定波数 $k_{\ast}$ を示す（FHN は $\beta=0.04$、Gray–Scott は $F=0.03$）。

### 3D パターン名と幾何（プライマ）

Shoji et al. や本デモのギャラリーで使う名称は、**活性成分 $u$（またはその偏差）の空間配置の対称性・トポロジー** を指す。反応拡散の厳密な定常解は下の単純な式そのものではないが、**同名パターンの幾何イメージ**として次の周期関数 $\phi(\mathbf{x})$ の **$\phi=0$ 等値面**（または $\phi$ の極大・極小ドメイン）で理解できる。

![典型 3D パターンの $\phi=0$ 等値面と $z=L/2$ 断面（幾何プライマ）](figures/turing_3d_geometry_primer.png)

生成: [`turing_3d_geometry_primer.py`](turing_3d_geometry_primer.py)（数値積分なし・フーリエ / TPMS の原型のみ）。

| 名称（本リポジトリ） | 原型 $\phi(\mathbf{x})$（$k=2\pi/L$） | 見え方 |
|----------------------|----------------------------------------|--------|
| **Lamella（ラメラ）** | $\phi=\cos(kz)$ | $z$ に垂直な層（板） |
| **Perforated lamella** | $\phi=\cos(kz)+\alpha\cos(kx)\cos(ky)$ | 層内に穴の開いた層 |
| **BCC** | $\phi=\cos(kx)+\cos(ky)+\cos(kz)$ | 立方系の斑点／ドメイン（体心立方モチーフ） |
| **FCC** | $\phi=\sum_{\langle111\rangle}\cos(\mathbf{k}\negthinspace\cdot\negthinspace\mathbf{x})$（4 本） | 面心立方型の対称性 |
| **Single gyroid** | $\phi=\sin kx\cos ky+\sin ky\cos kz+\sin kz\cos kx$ | 1 つの gyroid ネットワーク（TPMS） |
| **Double gyroid** | $\phi=\cos kx\sin ky+\cos ky\sin kz+\cos kz\sin kx$ | 二重ネットワーク gyroid の低モード近似 |
| **Diamond** | $\phi=\sin kx\sin ky\sin kz+\cos kx\cos ky\cos kz$ | Schwarz **D** 型 TPMS |
| **Fddd** | $\phi=\cos(kx)+\cos(1.31\thinspace ky)+\cos(0.87\thinspace kz)$ | 直方晶（非等方）の 3 波和 |

- **TPMS**（triply periodic minimal surface）: 周期境界内で $\phi=0$ が極小曲面に近い形状を与える曲面族。gyroid・diamond はその代表。
- **BCC / FCC**: 結晶構造の名前が付いた **波数ベクトルの対称性** の呼び方。2D の「斑点」と同様、3D では立方・面心立方のモジュレーションに対応する。
- 本 [`turing_3d.py`](turing_3d.py) の定常パターンは、$L,\beta,B,F$ と初期条件で上記のどれか（または変形）に **近い** 形になる（原著 Fig. 1）。

## 出力

- `results/turing_3d_fhn_gallery.png` / `results/turing_3d_fhn_analysis.png`
- `results/turing_3d_brusselator_gallery.png` / `results/turing_3d_brusselator_analysis.png`
- `results/turing_3d_gray_scott_gallery.png` / `results/turing_3d_gray_scott_analysis.png`
- `results/turing_3d_{fhn,brusselator,gray_scott}_surface_<slug>.gif` — $u$ 等値面の 360° 回転（[`Swift_Hohenberg_3d`](../../../1_3_biharmonic_term/swift_hohenberg/swift_hohenberg_3d/swift_hohenberg_3d.md) と同型）
- `meshes/turing_3d_*_surface_<slug>.obj` — 同上メッシュ（3D Viewer 用）

等値面レベル（原著の可視化に合わせる）: FHN $u=0.05$, Brusselator $u=2.7$, Gray–Scott $u=0.5$。

ギャラリーは $u$ の **$z$ 中央断面**。解析図は「数理解析」参照。幾何プライマ図は `results/turing_3d_geometry_primer.png`。

等値面メッシュは `scikit-image` の `marching_cubes` を推奨（未インストール時はボクセル境界フォールバック）。

## 実行

```bash
cd python/1_continuous_scheme/1_1_diffusion_term/turing/turing_3d
python3 turing_3d.py
```

幾何プライマ図のみ再生成:

```bash
cd python/1_continuous_scheme/1_1_diffusion_term/turing/turing_3d
python3 turing_3d_geometry_primer.py
```

| 環境変数 | 既定 | 意味 |
|----------|------|------|
| `TURING_3D_QUICK` | 未設定 | `1`/`true`/`yes` で $N=24$, 2500 ステップ, 各モデル 2–3 ケース |
| `TURING_3D_NOISE` | 0 | 各ステップの一様乱数強度（原著の $\sigma$ に相当） |
| `TURING_3D_SKIP_ISOSURFACE` | 未設定 | `1` で等値面 GIF・OBJ をスキップ |
| `TURING_3D_SKIP_OBJ` | 未設定 | `1` で OBJ のみスキップ（GIF は生成） |

### 依存

`numpy`, `matplotlib`, **`scikit-image`**（等値面推奨、`python/requirements.txt`）。
