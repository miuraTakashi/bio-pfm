# Eden 成長 2D（格子上の周辺点ランダム占有によるコンパクトクラスター成長）

> **原モデル**: Eden (1961)。このページはその再実装と解説です（文献は出典の節を参照）。

![eden の代表的な出力](figures/eden__growth_rule-eden__field-occupancy__case-cluster.png)

対応スクリプト: [`eden.py`](eden.py)。中央の種から周辺点をランダムに占有してクラスターを成長させ、複数シードでボックスカウント次元を推定する。枝分かれする対照モデルは [DLA](../dla/dla.md)。

## モデルの導出（現象論）

**Eden 成長** は、格子界面のランダム付着でクラスターが拡大する（細胞コロニーの増殖モデルとして導入）。

- **仮説**: 占有セルに隣接する空セル（周辺点）が、等確率で 1 つずつ占有される。拡散場がないため遮蔽効果はなく、クラスターはコンパクト（内部に穴のない塊）になる。
- **保存則**: 占有セル数は 1 ステップに 1 ずつ単調増加（拡散なし）。
- 離散付着ルールそのものは KPZ 方程式ではないが、粗い界面の揺らぎは KPZ 普遍性クラスに属するとされる（下掲 KPZ 文献）。

## 離散モデル

- **格子**: $L\times L$ 正方格子（既定 $L=64$）。占有 $g(x,y)\in\{0,1\}$。初期は中央 $(L/2,L/2)$ の 1 点のみ占有。
- **周辺点集合**: 4 近傍のいずれかが占有されている空セル。外周 1 列は候補に含めない（`get_boundary_cells` は $1\le x,y\le L-2$ のみ走査。非周期）。
- **更新**: 各ステップで周辺点集合から 1 点を一様ランダムに選び占有する（Eden 原著のいわゆるバージョン A）。`n_steps` 回、または周辺点がなくなるまで繰り返す。

## 出典（原著・標準文献）

- **Eden, M.** (1961). A two-dimensional growth process. *Proceedings of the Fourth Berkeley Symposium on Mathematical Statistics and Probability*, Vol. 4: Contributions to Biology and Problems of Medicine, 223–239. University of California Press. <https://projecteuclid.org/euclid.bsmsp/1200512888>
- **Family, F. & Vicsek, T.** (1985). Scaling of the active zone in the Eden process on percolation networks and the ballistic deposition model. *Journal of Physics A: Mathematical and General*, **18**(2), L75–L81. <https://doi.org/10.1088/0305-4470/18/2/005>
- **Kardar, M., Parisi, G. & Zhang, Y.-C.** (1986). Dynamic scaling of growing interfaces. *Physical Review Letters*, **56**(9), 889–892. <https://doi.org/10.1103/PhysRevLett.56.889>（Eden 界面粗さが属する KPZ 普遍性クラスの連続記述）
- **Mathematica（移植元）**: `Mathematica/2_discrete_scheme/2_1_lattice_base/eden/2.1.3.Eden.nb`

## 数値計算スキーム

- 逐次モンテカルロ。毎ステップ格子全体を走査して周辺点リストを作り直す（$O(L^2)$／ステップ、既定サイズでは十分速い）。
- スナップショットは `record_every` ステップごとと最終ステップに保存（GIF 用）。
- **ボックスカウント**: 占有格子を一辺 $s=2,4,8,\ldots\le L/2$ の箱で覆い、占有箱数 $N(s)$ の $\log N(s)$ を $\log(1/s)$ に最小二乗当てはめした傾きを次元 $D$ とする（`box_counting_dimension`）。シード 42–51 の 10 サンプルで実施。コンパクトクラスターなので $D\approx2$ が期待値（有限サイズでは小さめに出る）。

## パラメータ一覧

`run_eden()` の既定値（`main()` は既定のまま、シードのみ変えて呼ぶ）。

| 識別子 | 記号 | 既定値 | 単位 | 意味 |
|--------|------|--------|------|------|
| `system_size` | $L$ | 64 | 格子 | 格子一辺 |
| `n_steps` | — | 1000 | ステップ | 占有ステップ数（= 追加セル数） |
| `seed` | — | 42 | — | 乱数シード（`main()` の多サンプルは 42–51） |
| `record_every` | — | 10 | ステップ | スナップショット保存間隔 |
| `n_samples` | — | 10 | — | ボックスカウント用サンプル数（`main()` 内） |

## 出力

- `results/eden.png` — 最終クラスター（シード 42）
- `results/eden.gif` — 成長過程のアニメーション
- `results/eden_samples.png` — 10 シードのクラスターと推定次元
- `results/eden_boxcount.png` — ボックスカウント曲線と次元の分布
- `data/eden_fractal_dimensions.csv` — 推定したフラクタル次元（sample, seed, fractal_dimension）

## 実行

```bash
cd python/2_discrete_scheme/2_1_lattice_base/eden
python3 eden.py
```

## 2D pattern stock
- (1) 終了時刻の半分 (2) 終了時刻 で50%ずつ
