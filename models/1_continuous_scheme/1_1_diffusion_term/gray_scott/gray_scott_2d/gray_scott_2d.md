# Gray–Scott 2D（Pearson 1993 の 12 パターン分類 α–μ）

> **原モデル**: Gray–Scott model; 2D classification after Pearson (1993)。このページはその再実装と解説です（文献は出典の節を参照）。

![gray_scott_2d の代表的な出力](figures/gray_scott_2d__f-0p026__k-0p061__field-u__case-lambda.png)

**同梱スクリプト**: [`gray_scott_2d.py`](gray_scott_2d.py)

2D 周期領域で Gray–Scott 系を陽的に積分し、Pearson (1993) 図3 の 12 分類（α–μ）に対応する $(F,k)$ 代表点の最終 $u$ を 4 行×3 列に並べる。1D の自己複製パルスは [`gray_scott_1d`](../gray_scott_1d/gray_scott_1d.md)。

## モデルの導出（現象論）

Gray–Scott 反応拡散は 2D でも **局所反応＋拡散** の同型から導かれる。

- **現象**: Pearson 分類に対応する 2D パターン（spots, stripes, worms）。
- **仮説**: 等方拡散、均質領域。
- 次節の 2D 支配方程式は 1D モデルの自然な拡張。

## 支配方程式

基質 $u$、触媒 $v$ の 2 次元 Gray–Scott 系

$$
\frac{\partial u}{\partial t} = D_u \nabla^2 u - uv^2 + F(1-u),
$$

$$
\frac{\partial v}{\partial t} = D_v \nabla^2 v + uv^2 - (F+k)v.
$$

$F$ は供給率、$k$ は触媒の除去率。拡散係数比 $D_u/D_v=2$ は Pearson (1993) と同じ。

- **境界条件**: 周期境界。
- **初期条件**: 一様状態 $(u,v)=(1,0)$ の中央正方形（一辺 $n/4$ セル）を $(u,v)=(1/2,1/4)$ とし、全域に $[0,0.02)$ の一様乱数を加える（Pearson と同型の初期化）。

## 出典（原著・標準文献）

- Pearson, J. E. (1993). Complex patterns in a simple system. *Science*, 261(5118), 189–192. <https://doi.org/10.1126/science.261.5118.189>（図3の 12 分類 α–μ）
- 各 (F, k) の代表点: Munafo, *Pearson's Classification*（xmorphia） <https://mrob.com/pub/comp/xmorphia/pearson-classes.html>
- **Mathematica**: `1.1.11.GrayScott.nb`

### 公開実装との類似（コード出典の注記）

本スクリプトは上記 Mathematica ノートからの移植・拡張であり、下記サイトのソースを転載したものではない。ただし `simulate_gray_scott_2d` の既定 `Du=0.16`, `Dv=0.08`, `F=0.035`, `k=0.065` と中央正方形種 $(u,v)=(1/2,1/4)$ は、Web 上の Gray–Scott デモで広く共有される組であり、類似度が高い。

- Rougier, N. P. `gray-scott.py`（パラメータ注記: aliensaint RD アプレット）。<https://github.com/rougier/numpy-tutorial/blob/master/scripts/gray-scott.py> および <https://www.labri.fr/perso/nrougier/from-python-to-numpy/code/gray_scott.py>
- aliensaint Gray–Scott アプレット（Rougier がパラメータ出典として記載）: <http://www.aliensaint.com/uo/java/rd/>
- Sims, K. *Reaction-Diffusion Tutorial*（Gray–Scott デモの普及元。拡散係数のスケールは本実装と異なる）: <https://www.karlsims.com/rd.html>
- 周期境界 5 点ラプラシアンを `np.roll` で書く型: 例 <https://github.com/alifelab/alife_book_src/blob/master/chap02/gray_scott.py>（拡散係数の物理スケールは本実装と異なる）

## 数値計算スキーム

- **空間**: $n\times n$ 格子、5 点ラプラシアン（`np.roll` による周期境界、`laplacian_2d`）。
- **時間**: 陽的オイラー（$\Delta t=1$）。$D_u\Delta t/\Delta x^2=0.16\le 1/4$ で 2D 陽的拡散の安定条件を満たす。
- 12 個の $(F,k)$（`PEARSON_1993_FIG3`、主に Munafo の各クラス代表例。η, ι は近傍クラスの代表値）をそれぞれ同じ初期化・同じ乱数シードで独立に積分する。

## パラメータ一覧

既定値は `simulate_gray_scott_2d` の引数既定。`main()` は `n=112`, `n_steps=6000`（環境変数で変更可）を渡し、$F,k$ は `PEARSON_1993_FIG3` の 12 組を使う。

| 識別子 | 記号 | 既定値 | 単位 | 意味 |
|--------|------|--------|------|------|
| `n` | $n$ | 128（`main` は 112） | — | 格子一辺の点数 |
| `Du` | $D_u$ | 0.16 | — | 基質の拡散係数 |
| `Dv` | $D_v$ | 0.08 | — | 触媒の拡散係数 |
| `F` | $F$ | 0.035（`main` は表の 12 組） | — | 供給率 |
| `k` | $k$ | 0.065（`main` は表の 12 組） | — | 除去率 |
| `dx` | $\Delta x$ | 1.0 | — | 格子間隔 |
| `dt` | $\Delta t$ | 1.0 | — | 時間刻み |
| `n_steps` | — | 8000（`main` は 6000） | — | ステップ数 |
| `seed` | — | 42 | — | 初期乱数のシード |

`PEARSON_1993_FIG3` の $(F,k)$:

| クラス | $F$ | $k$ |
|--------|-----|-----|
| α | 0.010 | 0.047 |
| β | 0.014 | 0.039 |
| γ | 0.022 | 0.051 |
| δ | 0.030 | 0.055 |
| ε | 0.018 | 0.055 |
| ζ | 0.022 | 0.061 |
| η | 0.032 | 0.058 |
| θ | 0.030 | 0.057 |
| ι | 0.038 | 0.061 |
| κ | 0.050 | 0.063 |
| λ | 0.026 | 0.061 |
| μ | 0.046 | 0.065 |

## 数理解析

$(F,k)$ 平面における斑点・迷路・スパイラル等の分類が知られる（Pearson 分類）。本スクリプトは分類図・分岐解析は行わず、代表点の最終パターンを並べるのみ。

## 出力

- `results/gray_scott_2d.png` — 12 クラス（α–μ）の最終 $u$ を 4 行×3 列で表示（各パネルに $F,k$ を表記）

## 実行

```bash
cd python/1_continuous_scheme/1_1_diffusion_term/gray_scott/gray_scott_2d
python3 gray_scott_2d.py
```

| 環境変数 | 既定 | 意味 |
|----------|------|------|
| `GRAY_SCOTT_2D_N` | 112 | 格子一辺の点数（短縮実行用に小さくできる） |
| `GRAY_SCOTT_2D_N_STEPS` | 6000 | 時間ステップ数 |

## 2D pattern stock
- 12種類をそれぞれ100/12 % ずつ
