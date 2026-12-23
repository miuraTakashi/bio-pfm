# Cellular Potts 2D 細胞選別（差次接着による選別、Graner & Glazier 1992 Fig. 1）

> **原モデル**: Graner & Glazier (1992)。このページはその再実装と解説です（文献は出典の節を参照）。

![cellular_potts_cell_sorting の代表的な出力](figures/cellular_potts_cell_sorting__temperature-10__field-cell_type__case-sorted-mcs-400.png)

対応スクリプト:

| スクリプト | 内容 |
|------------|------|
| [`cellular_potts_cell_sorting.py`](cellular_potts_cell_sorting.py) | Fig. 1 型の選別時系列（メイン） |
| [`cpm_boundary_draw.py`](cpm_boundary_draw.py) | 格子スナップショット描画ユーティリティ |

## モデルの導出（現象論）

- **現象**: 異型接着性のある細胞が **homotypic 凝集** により選別される（Steinberg 差次接着の Potts 版）。
- **仮説**: 拡張 Potts 模型 — 格子 $\sigma_i$（細胞 ID）、型 $\tau(\sigma)$、界面エネルギー $J(\tau,\tau')$、面積制約 $\lambda(A_c-A_{\tau})^2$。
- **更新**: ランダムコピー試行 + Metropolis（温度 $T$）；1 MCS = $16 L_x L_y$ 試行。
- 詳細つり合いから平衡分布 $\propto e^{-E/T}$。

## 離散モデル（Hamiltonian）

$$
E = \sum_{\langle i,j\rangle,\thinspace\sigma_i\neq\sigma_j} J(\tau(\sigma_i),\tau(\sigma_j))
+ \lambda \sum_{\text{cells }c} (A_c - A_{\tau(c)})^2\thinspace\theta(A_{\tau(c)}).
$$

型: medium (M), dark (d), light (l)。第 1 項は **8 近傍**（最近接＋対角）の異種 ID 対について和をとる。$\theta(A_{\tau(c)})$ は目標面積が正の型（細胞）にのみ面積制約をかけることを表し、medium（ID 0）は制約なし。論文値 $J_{dd}=2$, $J_{dl}=11$, $J_{ll}=14$, $J_{dM}=J_{lM}=16$, $\lambda=1$, $T=10$, $A\approx 40$。

## 出典（原著・標準文献）

- Graner, F., & Glazier, J. A. (1992). Simulation of biological cell sorting using a two-dimensional extended Potts model. *Phys. Rev. Lett.*, 69(13), 2013–2016. <https://doi.org/10.1103/PhysRevLett.69.2013>
- PDF（手元）: `References/cellular_potts_cell_sorting/Graner and Glazier 1992 - Simulation of biological cell sorting using a two-dimensional extended Potts model.pdf`
- **Mathematica**: `CellularPottsSorting2D.generated.nb`

### 公開実装との類似（コード出典の注記）

本スクリプトは純 Python の再実装であり、下記フレームワークのソースを転載したものではない。$J$ の数値は Graner & Glazier (1992) の論文値で、同じ論文を再現する公開デモとパラメータが一致する。

- Artistoo *Back to the Classics: Cell Sorting*: <https://artistoo.net/explorables/Explorable-CellSorting.html>
- CompuCell3D 細胞選別チュートリアル（XML/Python フロントエンド）: <https://compucell3d.org/>

## 数値計算スキーム

- 純 Python CPM（CompuCell3D 不要）。`CELL_POTTS_USE_NUMBA=1` で同じ更新則の Numba JIT 版を使う。
- **コピー試行**: 格子点 $i$ を一様に選び、その **4 近傍**（上下左右）から 1 点 $j$ を一様に選んで $\sigma_i\leftarrow\sigma_j$ を提案する。同一 ID なら棄却。面積 1 の細胞が最後の格子点を失う提案も棄却。
- **エネルギー差**: 接触エネルギー差 $\Delta E_{\mathrm{contact}}$ は **8 近傍**結合で計算（コピー近傍 4 とエネルギー近傍 8 は異なる）。面積項は変化する 2 細胞（medium 以外）について $\lambda[(A\mp1-A_0)^2-(A-A_0)^2]$。
- **受理**: Metropolis。$\Delta E\le0$ なら受理、それ以外は確率 $e^{-\Delta E/T}$。$T=0$ では $\Delta E\le0$ のみ受理。
- **境界**: **非周期**（格子外の近傍は存在しないものとして扱う。`_neighbor_index_table` は範囲外の点を除外）。初期集合体は外周から 8 格子離して置く。
- **連結性**（任意）: `CELL_POTTS_ENFORCE_CONNECTIVITY=1` で、コピー後に元の細胞が 4 連結でなくなる試行を BFS で検出して棄却（既定は無効）。
- 1 MCS = `MCS_MULTIPLIER` × $N_x N_y$ 回の試行（既定 16 × 格子点数、原著どおり）。
- パイプライン: 中央に $5\times8$ の矩形細胞（全て dark 型）を並べる → 400 MCS 平衡化 → 各細胞を確率 1/2 で dark / light に割当 → 10000 MCS。静止画パネルは表示前に複製に対し $T=0$ で 2 MCS（`ANNEAL_MCS`）アニールする（GIF フレームはアニールなし）。

## パラメータ一覧

主な既定値（モジュール定数。`main()` は環境変数で上書き可能）:

| 識別子 | 記号 | 既定値 | 単位 | 意味 |
|--------|------|--------|------|------|
| `J_MATRIX` | $J(\tau,\tau')$ | $J_{dd}=2$, $J_{dl}=11$, $J_{ll}=14$, $J_{dM}=J_{lM}=16$, $J_{MM}=0$ | — | 接触エネルギー（Graner & Glazier 1992） |
| `LAMBDA_AREA` | $\lambda$ | 1.0 | — | 面積制約の強さ |
| `TEMPERATURE` | $T$ | 10.0 | — | Metropolis 温度 |
| `NX`, `NY` | $N_x, N_y$ | 100, 100 | 格子 | 格子サイズ |
| `N_ROWS`, `N_COLS` | — | 5, 8 | — | 初期の矩形細胞の行数・列数（40 細胞） |
| `TARGET_AREA` | $A_0$ | 40 | 格子 | 目標面積（dark・light 共通） |
| `EQUIL_MCS` | — | 400 | MCS | 型割当前の平衡化 |
| `SORT_MCS` | — | 10000 | MCS | 選別の総 MCS |
| `FIG1_SNAPSHOT_MCS` | — | (0, 1, 100, 1000, 4000, 10000) | MCS | 静止画パネルの時刻 |
| `ANNEAL_MCS` | — | 2 | MCS | 表示前の $T=0$ アニール |
| `MCS_MULTIPLIER` | — | 16 | — | 1 MCS あたりの試行数（格子点数 × 16、原著どおり） |
| `RNG_SEED` | — | 42 | — | 乱数シード |

短縮実行（`CELL_POTTS_FIG1_QUICK=1`）では $56\times56$ 格子、$4\times5$ 細胞、平衡化 80 MCS、選別 400 MCS、試行倍率 4、パネル時刻 (0, 1, 40, 120, 250, 400)。

## 出力

- `results/cellular_potts_cell_sorting_fig1.png`
- `results/cellular_potts_cell_sorting_fig1.gif`

## 実行

```bash
cd python/2_discrete_scheme/2_1_lattice_base/cellular_potts_cell_sorting
python3 cellular_potts_cell_sorting.py
```

| 環境変数 | 既定 | 意味 |
|----------|------|------|
| `CELL_POTTS_MCS` | 10000 | 総 MCS 数（`SORT_MCS`）の上書き |
| `CELL_POTTS_FIG1_QUICK` | 未設定 | `1` で短縮実行（CI / `run_tests.sh`）。サイズ・MCS 系の環境変数より優先 |
| `CELL_POTTS_USE_NUMBA` | `0` | `1` で Numba JIT 経路を使用（未導入環境では pure Python にフォールバック） |
| `CELL_POTTS_SEED` | 42 | 乱数シード |
| `CELL_POTTS_NX`, `CELL_POTTS_NY` | 100, 100 | 格子サイズ |
| `CELL_POTTS_ROWS`, `CELL_POTTS_COLS` | 5, 8 | 初期細胞配置の行数・列数 |
| `CELL_POTTS_EQUIL_MCS` | 400 | 平衡化 MCS |
| `CELL_POTTS_MCS_MULT` | 16 | 1 MCS あたりの試行倍率 |
| `CELL_POTTS_FIG1_SNAPSHOTS` | `FIG1_SNAPSHOT_MCS` | 静止画に並べる MCS（カンマ区切り） |
| `CELL_POTTS_GIF_SNAPSHOTS` | 0, 1, 2, 5, …, 8000, 最終 | GIF のフレームにする MCS（カンマ区切り。0 と最終 MCS は自動で追加） |
| `CELL_POTTS_GIF_FPS` | 4 | GIF のフレームレート |
| `CELL_POTTS_NO_BOUNDARIES` | 未設定 | `1` で細胞境界線を描かない |
| `CELL_POTTS_ENFORCE_CONNECTIVITY` | `0` | `1` でコピーが細胞の連結性を壊す試行を棄却 |

関連: [Kawasaki–Ising 選別](../kawasaki_ising_cell_sorting/kawasaki_ising_cell_sorting.md)（格子スピン交換型の対照モデル）。

## 2D pattern stock
- 異種接触 $J_{dl}=11$ と $J_{dl}=30$ の2点で50%ずつ。他の $J$ は現在の値のまま。