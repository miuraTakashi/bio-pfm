# Swift–Hohenberg 2D（二次項による縞–斑点パターン選択）

> **原モデル**: Swift & Hohenberg (1977)。このページはその再実装と解説です（文献は出典の節を参照）。

![swift_hohenberg_2d の代表的な出力](figures/swift_hohenberg_2d__q-1__r-0p1__field-u__case-q-1.png)

**同梱スクリプト**: [`swift_hohenberg_2d.py`](swift_hohenberg_2d.py)。1D 版は [`swift_hohenberg_1d`](../swift_hohenberg_1d/swift_hohenberg_1d.md)、3D 版は [`swift_hohenberg_3d`](../swift_hohenberg_3d/swift_hohenberg_3d.md)。

## モデルの導出（現象論）

2D でも SH は、Lyapunov 汎関数（勾配エネルギー）の **非保存型** 勾配流 $\partial_t u=-\delta E/\delta u$ として 4 階の反応拡散型方程式になる（Cahn–Hilliard のような物質保存型 $\partial_t u=\nabla^2(\delta E/\delta u)$ ではない。$u$ の空間平均は保存されない）。

- **現象**: 縞・六角・局所化パターン。
- **仮説**: 等方双調和；パラメータ $r$ で均一解の安定性が変わる。
- 次節の 2D Swift–Hohenberg 方程式へ。

## 支配方程式

2D Swift–Hohenberg 型（$(1+\nabla^2)^2$ 項を含む 4 階系の変種）。スクリプトでは **二次項** $q u^2$ を付加した形

$$
\frac{\partial u}{\partial t} = r\thinspace u + q\thinspace u^2 - (1+\nabla^2)^2 u - u^3
$$

を半陰式 FFT で積分する（$q=0$ で従来の立方のみの SH に一致）。領域 $[0,L)^2$、周期境界。初期値は既定で $u=0.01\thinspace\xi$（$\xi\sim N(0,1)$、seed 42）。固有値解析では縞初期値 $0.08\cos x$ または斑点初期値（$120^\circ$ の 3 方向 cos の重ね合わせ、振幅 0.08）を使う。

## 出典（原著・標準文献）

- Swift, J., & Hohenberg, P. C. (1977). Hydrodynamic fluctuations at the convective instability. *Physical Review A*, 15(1), 319–328. <https://doi.org/10.1103/PhysRevA.15.319>
- Cross, M. C., & Hohenberg, P. C. (1993). Pattern formation outside of equilibrium. *Reviews of Modern Physics*, 65(3), 851–1112. <https://doi.org/10.1103/RevModPhys.65.851>
- **Mathematica**: `1.1.2.SHH2D.nb`

### 公開実装との類似（コード出典の注記）

本スクリプトは上記 Mathematica ノートからの移植であり、下記のソースを転載したものではない。線形項 $r-(1-k^2)^2$ を陰的にするスペクトル半陰式は公開実装と式が近い。

- `swifthohenberg.py`（FFT 半陰式の一例）: <https://git.chaospott.de/pixel/pixelserver2/src/commit/5b2f7e4b5efdc27cb465e7fbfc84a97e360b0809/apps/swifthohenberg.py>

## 数値計算スキーム

- **空間**: FFT 擬スペクトル（`fft2`）、周期境界。$(1+\nabla^2)^2\to(1-|\mathbf{k}|^2)^2$。
- **時間**: 半陰式オイラー。線形部 $\hat L(\mathbf{k})=r-(1-|\mathbf{k}|^2)^2$ を陰的、非線形 $qu^2-u^3$ を陽的に扱う:

$$
\hat u^{n+1}=\frac{\hat u^n+\Delta t\thinspace\widehat{N(u^n)}}{1-\Delta t\thinspace\hat L(\mathbf{k})},\qquad N(u)=qu^2-u^3.
$$

- **縞秩序パラメータ** `stripe_order_metric`: $0.72\lt|\mathbf{k}|^2\lt 1.28$ のリング上のパワースペクトルを重みとした $S=|\langle e^{2i\theta}\rangle|$。
- **固有値** `leading_eigenvalue_linearized`: 線形化作用素 $J[u^{\ast}]v=rv+(2qu^{\ast}-3u^{{\ast}2})v-(1+\nabla^2)^2v$ の最大固有値を行列フリーで計算（SciPy の `eigsh`、失敗時 `lobpcg`、`eigs` の順。いずれも使えなければ NaN）。勾配流なので $J$ は対称。

## パラメータ一覧

`main()` の設定（`simulate_sh2d()` の既定は `n=128`, `L=4*np.pi`, `r=0.1`, `q=0`, `dt=1.0`, `n_steps=1000`, `seed=42`）。

| 識別子 | 記号 | 既定値 | 単位 | 意味 |
|--------|------|--------|------|------|
| `L` | $L$ | $10\pi$ | — | 領域一辺（臨界波長 $\lambda_c\approx 2\pi$ の約 5 倍） |
| `r` | $r$ | 0.1 | — | 制御パラメータ |
| `q_values` | $q$ | $-1,-0.8,\ldots,1$ | — | 二次項係数のスキャン（11 値） |
| `n_main` | $N$ | 320 | — | 格子数（一辺、$q$ スキャン） |
| `dt` | $\Delta t$ | 0.8 | — | 時間刻み |
| `n_steps` | — | 1100 | — | ステップ数（$q$ スキャン） |
| `seed` | — | 42 | — | 初期乱数シード |
| `q_eigs` | $q$ | $0,0.2,\ldots,1$ | — | 固有値解析の $q$ |
| `n_eig` | — | 96 | — | 固有値解析の格子数（積分 700 ステップ、$\Delta t=0.8$） |

## 数理解析

### stripe–spot 選択（解析と数値）

- **勾配流**: 上式は Lyapunov 汎関数

  $$
  E[u]=\int\left[\frac{1}{2}\bigl((1+\nabla^2)u\bigr)^2-\frac{r}{2}u^2-\frac{q}{3}u^3+\frac{1}{4}u^4\right]\mathrm{d}x
  $$

  の勾配流 $\partial_t u=-\delta E/\delta u$ として書ける。
- **対称性**: $q\neq 0$ で $u\mapsto -u$ が破れるため、弱非線形で六角（斑点系）振幅に二次項が入りやすく、一方単一 roll 縞の主モード $\cos(kx)$ では空間平均で $\int\cos^3=0$ となり同次の二次結合が弱い、という標準的なパターン選択のメカニズム（Cross & Hohenberg 1993 の枠組み）がある。
- **半解析境界**: 単一モード縞 $u=A\cos(k\cdot x)$ と、$120^\circ$ の 3 本の単位波数の重ね合わせ $\psi_{\mathrm{hex}}$ に対する 1 自由度変分で $E$ を最小化し、$E_{\mathrm{roll}}^{\ast}=E_{\mathrm{hex}}^{\ast}$ となる $(r,q)$ 曲線を $q$ の走査と線形補間で求める関数 `variational_stripe_spot_boundary` を用意している（厳密な分岐解析ではなく **試行関数近似**）。
- **数値フェーズ図**: `phase_diagram_numerical` は各 $(r,q)$ で積分し、$|k|\approx 1$ のリング上のパワーの角二重モーメント（`stripe_order_metric`、$S\approx 1$ で縞寄り、$S\approx 0$ で斑点寄り）を 2D 配列で返す。
- **既定の `main()` が実行するもの**: 上の 2 関数（変分境界・数値フェーズ図）は **呼ばれず**、重ね描きや $|q|\sim\sqrt{r}$ の最小二乗曲線も描かない。`main()` の出力は[出力](#出力)の 2 枚。

## 出力

- `results/swift_hohenberg_2d.png`: $r=0.1$、$L=10\pi$、$n=320$、$\Delta t=0.8$、1100 ステップ、seed 42 の乱数初期値で、$q=-1,-0.8,\ldots,1$（0.2 刻み、11 枚）の最終 $u$ を横並びに表示。各パネルに `stripe_order_metric` の値 $S$ を付記。
- `results/swift_hohenberg_2d_analysis_eigen.png`: $r=0.1$、$L=10\pi$、$n=96$、$q=0,0.2,\ldots,1$ について、縞初期値 `initial_stripe_field` と斑点（3 方向 cos）初期値 `initial_spot_field` からそれぞれ 700 ステップ（$\Delta t=0.8$）積分した状態の線形化作用素の最大固有値（`leading_eigenvalue_linearized`）を $q$ に対してプロット。

## 実行

```bash
cd python/1_continuous_scheme/1_3_biharmonic_term/swift_hohenberg/swift_hohenberg_2d
python3 swift_hohenberg_2d.py
```


## 2D pattern stock
- 異なるｑ(11種類)を9%ずつ
