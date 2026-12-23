# Swift–Hohenberg 3D（ラメラ・立方・gyroid・HCP/FCC 型の 3 次元周期構造）

> **原モデル**: Swift & Hohenberg (1977)。このページはその再実装と解説です（文献は出典の節を参照）。

![swift_hohenberg_3d の代表的な出力](figures/swift_hohenberg_3d_gallery.png)

対応スクリプト: [`swift_hohenberg_3d.py`](swift_hohenberg_3d.py)。1D 版は [`swift_hohenberg_1d`](../swift_hohenberg_1d/swift_hohenberg_1d.md)、2D 版は [`swift_hohenberg_2d`](../swift_hohenberg_2d/swift_hohenberg_2d.md)。

3 次元の Swift–Hohenberg / Landau–Brazovskii 型。2D 版と同型の **二次項** $q u^2$ 付きモデルを、周期境界・**半陰式 FFT**（`fftn` / `ifftn`）で積分する。

## モデルの導出（現象論）

3D Swift–Hohenberg は **3D 勾配エネルギー**（Lyapunov 汎関数）の非保存型勾配流 $\partial_t u=-\delta E/\delta u$ として導入される（汎関数の形は [2D 版](../swift_hohenberg_2d/swift_hohenberg_2d.md#数理解析) と同じ）。

- **現象**: 3D 周期構造（ラメラ、立方格子状の斑点、gyroid 型、六角柱・密積型）。
- **仮説**: 臨界波数 1 を選ぶ等方 $(1+\nabla^2)^2$ 演算子と、振幅を飽和させる $-u^3$、$u\mapsto -u$ 対称性を破る $qu^2$。
- 次節の 3D 支配方程式は 1D/2D と同型の現象論的拡張。

## 支配方程式

$$
\frac{\partial u}{\partial t} = r\thinspace u + q\thinspace u^2 - (1+\nabla^2)^2 u - u^3
$$

$(1+\nabla^2)^2$ を展開すると 4 階の空間微分項（双調和型）を含む。$q=0$ で立方非線形のみの標準 SH に一致。領域 $[0,L)^3$、周期境界。

## 代表的な 3D パターン（本デモの初期条件）

$k_0=2\pi/L$ は領域の基本波数（SH が選ぶ $|\mathbf{k}|\approx 1$ とは一般に異なる）。初期値の振幅は 0.1（ノイズ初期値は標準偏差 0.05）、HCP・FCC 型は RMS で正規化してから掛ける。

| 初期条件 | 期待される構造 |
|----------|----------------|
| $\cos(k_0 z)$ または $\cos(k_0 x)$ | **ラメラ**（層状） |
| $\cos k_0x+\cos k_0y+\cos k_0z$（〈100〉3 波）, $q \gt 0$ | **単純立方（SC）/ 斑点**系の種（BCC には〈110〉族 6 波が必要。関数名・ファイル名の `bcc` は歴史的名称） |
| $\cos k_0x\sin k_0y+\cos k_0y\sin k_0z+\cos k_0z\sin k_0x$ | **gyroid 型** TPMS に近いモチーフ |
| $xy$ 面内の $120^\circ$ 3 波（basal 六角）$+0.28\cos k_0z$ | **HCP**（六角密積）型の種 |
| 4 本の〈111〉族平面波 | **FCC**（面心立方）型の種 |
| $\cos(k_0x)$, $q\lt 0$ | **円筒／縞**配向（`stripe tubes`） |
| ノイズ + 適当な $(r,q)$ | 自発的な斑点・ラメラ選択 |

## 出典（原著・標準文献）

- Swift, J., & Hohenberg, P. C. (1977). Hydrodynamic fluctuations at the convective instability. *Physical Review A*, 15(1), 319–328. <https://doi.org/10.1103/PhysRevA.15.319>
- Cross, M. C., & Hohenberg, P. C. (1993). Pattern formation outside of equilibrium. *Reviews of Modern Physics*, 65(3), 851–1112. <https://doi.org/10.1103/RevModPhys.65.851>
- 2D 実装: [`swift_hohenberg_2d`](../swift_hohenberg_2d/swift_hohenberg_2d.md)

## 数値計算スキーム

- **線形**: $r u - (1+\nabla^2)^2 u$ をフーリエ空間で陰的（$\hat u^{n+1} = (\hat u^n + \Delta t\thinspace\widehat{N(u^n)}) / (1 - \Delta t\thinspace L_{\mathrm{op}})$, $L_{\mathrm{op}} = r - (1-k^2)^2$）
- **非線形**: $N(u)=q u^2 - u^3$ を陽的
- **境界**: 周期（3D FFT `fftn` / `ifftn`）
- **パターン判定** `pattern_label`: $0.72\lt|\mathbf{k}|^2\lt 1.28$ のシェル上のパワー分布のエントロピーと最大値から `lamella/stripe` / `bcc/spot` / `isotropic` を付ける簡易ラベル。
- **等値面**: `scipy.ndimage.gaussian_filter`（$\sigma=0.4$）で平滑化したうえで **`scikit-image` の `marching_cubes`（Lewiner）** で三角メッシュ化（未インストール時はボクセル境界のフォールバック）。GIF と OBJ は同一メッシュから生成する。

## パラメータ一覧

`main()` は 3 種類の計算を行い、設定がそれぞれ異なる（`SH3DParams` の既定は `n=72`, `L=6*np.pi`, `r=0.2`, `q=0`, `dt=0.45`, `n_steps=1400`, `seed=42`）。

### ギャラリー（`swift_hohenberg_3d_gallery.png`）

| 識別子 | 記号 | 既定値 | 単位 | 意味 |
|--------|------|--------|------|------|
| `n` | $N$ | 72（QUICK: 48） | — | 格子数（一辺） |
| `L` | $L$ | $6\pi$（QUICK: $4\pi$） | — | 領域一辺 |
| `dt` | $\Delta t$ | 0.45（QUICK: 0.5） | — | 時間刻み |
| `n_steps` | — | 1400（QUICK: 600） | — | ステップ数 |
| `r` | $r$ | 0.17–0.28（ケースごと） | — | 制御パラメータ |
| `q` | $q$ | $-0.25$–$0.6$（ケースごと） | — | 二次項係数 |
| `seed` | — | $42+i$（$i$ はケース番号） | — | ノイズ初期値の乱数シード |

ケースは通常 9 個（`resolve_cases`）、QUICK では 6 個。

### 等値面 GIF・OBJ（`save_isosurface_showcase`）

| 識別子 | 記号 | 既定値 | 単位 | 意味 |
|--------|------|--------|------|------|
| `n` | $N$ | 60（QUICK: 48） | — | 格子数（一辺） |
| `L` | $L$ | $5\pi$ | — | 領域一辺 |
| `dt` | $\Delta t$ | 0.45 | — | 時間刻み |
| `n_steps` | — | 1200（QUICK: 700） | — | ステップ数 |
| `(r, q)` | $(r,q)$ | lamella_z (0.22, 0)、bcc_spots (0.2, 0.58)、gyroid (0.17, 0)、hcp (0.19, 0.42)、fcc (0.2, 0.48) | — | 各デモの制御パラメータ |
| `n_frames` | — | 96（QUICK: 48） | — | 回転 GIF のフレーム数 |

### 断面 GIF（`save_lamella_gif`、QUICK では実行しない）

| 識別子 | 記号 | 既定値 | 単位 | 意味 |
|--------|------|--------|------|------|
| `n` | $N$ | 64 | — | 格子数（一辺） |
| `L` | $L$ | $5\pi$ | — | 領域一辺 |
| `r`, `q` | $r$, $q$ | 0.22, 0 | — | 制御パラメータ |
| `dt` | $\Delta t$ | 0.45 | — | 時間刻み |
| `n_steps` | — | 1200 | — | ステップ数 |
| — | — | 0.12 | — | 初期ラメラ $\cos(k_0z)$ の振幅 |

## 出力

- `results/swift_hohenberg_3d_gallery.png` — 9 条件（QUICK: 6）の $z$ 中央断面ギャラリー
- `results/swift_hohenberg_3d_zero_surface_lamella_z.gif` — **$u=0$ 等値面**の 360° 回転（ラメラ）
- `results/swift_hohenberg_3d_zero_surface_bcc_spots.gif` — 同上（単純立方 SC / 斑点系；名称の `bcc` は歴史的）
- `results/swift_hohenberg_3d_zero_surface_gyroid.gif` — 同上（gyroid 種）
- `results/swift_hohenberg_3d_zero_surface_hcp.gif` — 同上（HCP / 六角密積型の種）
- `results/swift_hohenberg_3d_zero_surface_fcc.gif` — 同上（FCC / 面心立方型の種）
- `meshes/swift_hohenberg_3d_zero_surface_*.obj` — 上記 GIF と同じ $u=0$ 等値面メッシュ（[3D Viewer for VSCode](https://marketplace.visualstudio.com/items?itemName=slevesque.vscode-3dviewer) 等で回転プレビュー）
- `results/swift_hohenberg_3d_lamella.gif` — ラメラ例の $z$ 断面時間発展（フル実行時のみ。`SH3D_SKIP_SLICE_GIF=1` で省略可）

## 実行

依存: `numpy`, `scipy`, `matplotlib`, **`scikit-image`**（等値面 GIF 推奨、`python/requirements.txt`）。

```bash
cd python/1_continuous_scheme/1_3_biharmonic_term/swift_hohenberg/swift_hohenberg_3d
python3 swift_hohenberg_3d.py
```

| 環境変数 | 既定 | 意味 |
|----------|------|------|
| `SH3D_QUICK` | 未設定 | `1` で短縮実行（上表の QUICK 値、ギャラリー 6 ケース、等値面 GIF 48 フレーム、断面 GIF なし） |
| `SH3D_SKIP_ISOSURFACE` | 未設定 | `1` で等値面回転 GIF・OBJ をスキップ |
| `SH3D_SKIP_OBJ` | 未設定 | `1` で等値面 OBJ のみスキップ（GIF は生成） |
| `SH3D_SKIP_SLICE_GIF` | 未設定 | `1` で断面ラメラ GIF をスキップ |
