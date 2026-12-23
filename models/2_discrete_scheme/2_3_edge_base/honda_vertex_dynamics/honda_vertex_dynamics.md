# 本多型頂点動力学（2D 上皮 vertex model、周期境界・T1 転移による細胞配置の緩和）

> **原モデル**: Nagai & Honda (2001)。このページはその再実装と解説です（文献は出典の節を参照）。

![honda_vertex_dynamics の代表的な出力](figures/honda_vertex_dynamics__topology-vertex__field-cell_edges__case-epithelial-relaxation.png)

対応スクリプト: [`honda_vertex_dynamics.py`](honda_vertex_dynamics.py)。周期境界・T1 転移を含む。**詳細な式とアルゴリズム**は 2_3_edge_base/README.md（索引） を参照。

## モデルの導出（現象論）

**頂点モデル**（Honda 型）は、多角形細胞の **頂点位置** が力学平衡で更新される。

- **仮説**: 各辺に線張力、各細胞に面積弾性・周長弾性、さらに全細胞面積の和を領域面積に保つ大域面積項（角度項はない）；オーバーダンプ（overdamped）力学。
- **保存則**: 細胞数・トポロジー（T1 遷移）を明示。
- 次節の力の釣り合い／更新則が上皮力学の現象論。

## 支配方程式

細胞 $\alpha$ の面積 $A_\alpha$、周長 $P_\alpha$、辺 $e$ の長さ $\ell_e$:

$$
E = \sum_e \lambda \ell_e
+ \sum_\alpha \Bigl[\frac{K_A}{2}(A_\alpha-A_0)^2 + \frac{K_P}{2}(P_\alpha-P_0)^2\Bigr]
+ \frac{K_{\mathrm{vol}}}{2}\Bigl(\sum_\alpha A_\alpha - L_x L_y\Bigr)^2.
$$

**オーバーダンプ運動**（移動度 1）: 各頂点 $\mathbf{r}_v$ について

$$
\frac{d\mathbf{r}_v}{dt} = -\frac{\partial E}{\partial \mathbf{r}_v}.
$$

周期境界 $[0,L_x)\times[0,L_y)$（$L_x=L_y=1$）で、辺ベクトル・面積勾配は最小像で計算する。目標値は $A_0=L_xL_y/N_{\mathrm{cell}}$、$P_0$ = 初期周長の平均（`simulate` で未指定時）。辺長が閾値 $\ell_{\min}$ 未満になったら T1 転移（近傍交換）でトポロジーを更新する。

**初期条件**: 格子＋ジッターの種点（`layout="grid"`、既定 20 個）から周期 Voronoi 分割を作る（詳細は README.md）。

## 出典（原著・標準文献）

- 細胞パターンの幾何（Dirichlet 領域）: Honda, H. (1978). Description of cellular patterns by Dirichlet domains: the two-dimensional case. *Journal of Theoretical Biology*, 72(3), 523–543. <https://doi.org/10.1016/0022-5193(78)90315-6>
- 頂点動力学の原著: Nagai, T., & Honda, H. (2001). A dynamic cell model for the formation of epithelial tissues. *Philosophical Magazine B*, 81(7), 699–719. <https://doi.org/10.1080/13642810108205772>
- 上皮頂点モデルのレビュー的整理: Alt, S., Ganguly, P., & Salbreux, G. (2017). Vertex models: from cell mechanics to tissue morphogenesis. *Philosophical Transactions of the Royal Society B*, 372(1720), 20150520. <https://doi.org/10.1098/rstb.2015.0520>
- Farhadifar, R., Röper, J.-C., Aigouy, B., Eaton, S., & Jülicher, F. (2007). The influence of cell mechanics, cell–cell interactions, and proliferation on epithelial packing. *Current Biology*, 17(24), 2095–2104. <https://doi.org/10.1016/j.cub.2007.11.049>

### 公開実装との類似（コード出典の注記）

本スクリプトはアトラス用のデモ実装であり、第三者の公開ソースの転載ではない（Mathematica ノートの 1:1 移植でもない）。面積・周長・線張力のエネルギーは Nagai–Honda / Farhadifar 系の公開ソルバと近いが、言語・データ構造は異なる。

- Chaste `NagaiHondaForce`（C++）: <https://chaste.github.io/doxygen-releases/release_2018.1/classNagaiHondaForce.html>

## 数値計算スキーム

- **時間**: 陽的オイラー $\mathbf{r}\leftarrow\mathrm{wrap}(\mathbf{r}+\Delta t\thinspace\mathbf{F})$、$\mathbf{F}=-\nabla E$。
- **勾配**: $\partial A/\partial\mathbf{r}$ は最小像の隣接頂点公式、$\partial P/\partial\mathbf{r}$ は隣接二辺の単位ベクトル差、線張力は各無向辺に一度だけ $\lambda\hat{\mathbf{e}}$ を加える。
- **T1**: 閾値 $\ell_{\min}=\min(f_{\ell}\langle\ell\rangle,\thickspace0.016\sqrt{A_0})$ 未満の辺で T1 を試行（1 ステップ最大 40 回）。反転後に位相整合性を検査し、不正ならロールバック（詳細は親ディレクトリの README.md）。
- **初期化**: 種点を 3×3 タイル複製して `scipy.spatial.Voronoi` で分割し、中央タイルの領域を細胞とする。

## パラメータ一覧

`simulate` の既定値。`main()` は `dt=0.002` と環境変数由来の `n_steps`（既定 3600）・`snapshot_every`（既定 60）を渡す。

| 識別子 | 記号 | 既定値 | 単位 | 意味 |
|--------|------|--------|------|------|
| `n_steps` | — | 3600（関数既定 4000） | — | ステップ数 |
| `snapshot_every` | — | 60（関数既定 40） | — | スナップショット間隔 |
| `dt` | $\Delta t$ | 0.002 | — | 時間刻み |
| `lam` | $\lambda$ | 1.0 | — | 線張力 |
| `K_A` | $K_A$ | 6.0 | — | 面積弾性 |
| `K_P` | $K_P$ | 0.85 | — | 周長弾性 |
| `K_vol` | $K_{\mathrm{vol}}$ | 4.0 | — | 大域面積項 |
| `A0` | $A_0$ | `None` → $L_xL_y/N_{\mathrm{cell}}$ | — | 目標細胞面積 |
| `P0` | $P_0$ | `None` → 初期周長の平均 | — | 目標周長 |
| `l_min_frac` | $f_{\ell}$ | 0.038 | — | T1 辺長閾値の平均辺長に対する比 |
| `n_seeds` | — | 20 | — | Voronoi 種点数（細胞数） |
| `layout` | — | `"grid"` | — | 初期種点配置（`"grid"` / `"random"`） |
| `rng_seed` | — | 42 | — | RNG シード |
| `Lx`, `Ly` | $L_x, L_y$ | 1.0, 1.0 | — | 周期領域（`simulate` 内で固定） |

## 数理解析

- エネルギー最小構造や T1 ネットワークはパラメータとトポロジーに依存。本実装は **デモ用**で、実上皮の定量比較は主目的としない。

## 出力

- `results/honda_vertex_dynamics.png` — 初期（周期 Voronoi）と最終のシート
- `results/honda_vertex_dynamics.gif` — 時間発展（最大 180 フレーム）

## 実行

```bash
cd python/2_discrete_scheme/2_3_edge_base/honda_vertex_dynamics
python3 honda_vertex_dynamics.py
```

| 環境変数 | 既定 | 意味 |
|----------|------|------|
| `HONDA_VERTEX_N_STEPS` | 3600 | ステップ数 |
| `HONDA_VERTEX_SNAPSHOT_EVERY` | 60 | スナップショット間隔 |
