# Kernel-based Turing 2D（非局所カーネルによる斑点・縞パターン、Kondo 2017）

> **原モデル**: Kondo (2017)。このページはその再実装と解説です（文献は出典の節を参照）。

![kt の代表的な出力](figures/kt__kernel_case-7b__alpha-0p35__r_star-0p45__field-u__case-fig7b.png)

**同梱スクリプト**: [`kt.py`](kt.py)（**Kuramoto–Tsuzuki の略称 KT とは無関係**）。

## モデルの導出（現象論）

近距離と遠距離の活性化・抑制を空間カーネル $K$ にまとめ、2D 周期領域の活性 $u$ を相互作用の重み付き和で更新する。畳み込みに飽和写像 $\nu$ を適用した生成と線形減衰 $-\alpha u$ を組み合わせる。$\nu(r)=\min(\max(r,0),r_{\ast})$。この $\nu$ は拡散係数ではない。

掲載する実装に局所の Fick 拡散項はない。非局所相互作用の距離スケールがパターンの間隔を決め、飽和が振幅を制限する。生成・減衰があるため $\int u$ は一般に保存されない。

## 支配方程式

Kondo (2017) の式 (1.4) 型:

$$
\frac{\partial u}{\partial t} = \nu\bigl( (K {\ast} u)(x,t) \bigr) - \alpha u
$$

$K$ はメキシカンハット型などの非局所カーネル、$\nu$ は飽和付き区分線形写像。領域は 2D 周期（一辺 $n\Delta x$）。初期値は `main()` では各格子独立の一様乱数 $u\in[0,1)$。

## Mathematica ノート `KT.nb` について

`KT.nb` はリポジトリ上ほぼ空の場合があります。複素 Ginzburg–Landau（Kuramoto–Tsuzuki 系）のスタブとして言及されることがありますが、**本フォルダの Python は近藤のカーネル型 Turing モデル**です。

## 出典（原著・標準文献）

- Kondo, S. (2017). An updated kernel-based Turing model for studying the mechanisms of biological pattern formation. *Journal of Theoretical Biology*, 414, 120–127. <https://doi.org/10.1016/j.jtbi.2016.11.003>
- Ei, S.-I., Ishii, H., Kondo, S., Miura, T., & Tanaka, Y. (2021). Effective nonlocal kernels on reaction–diffusion networks. *Journal of Theoretical Biology*, 509, 110496. <https://doi.org/10.1016/j.jtbi.2020.110496>（式 (1.4) と飽和写像 $\nu$ の要約として参照）

## 数値計算スキーム

2D 周期領域・FFT による巡回畳み込み・陽的オイラー $u\leftarrow u+\Delta t\thinspace[\nu(K{\ast}u)-\alpha u]$。

- **`main()` 既定**: Kondo (2017) 付表 **Fig. 7A–C** を参考にした係数（`ampA`, `ampI`, `widthA`, `widthI`, `distA`, `distI`）で、本文の二ガウス和カーネルを周期距離 $r$ 上に構築。一部係数の調整を含む数値はソース内定数 `KT_FIG7_KERNEL` に収録されており、原著 PDF はリポジトリには含めません。突き合わせる場合は各自で論文を入手し、必要なら `References/kt/KT.pdf` を置いてください。初期値は論文と同様に **各格子一様 $[0,1]$**（`ic_uniform01=True`）。出力図は論文 Fig. 7 と同型の **Kernel (x) / FT / Result** の 3 列（Kernel・FT は 1 次元式の周期サンプル）。
- **補助関数**: メキシカンハット型 `build_mexican_hat_kernel_2d`、三ガウス合成 `build_kernel_two_length_scales_2d` も利用可能。

## パラメータ一覧

空間は cell 間距離を単位とした 2D 周期領域。時間・活性はデモの無次元設定。

`main()` の値（関数 `simulate_kondo_kt_2d()` の既定が異なる場合は意味欄に記載）。

| 識別子 | 記号 | 既定値 | 単位 | 意味 |
|---|---|---|---|---|
| `n` | $n$ | 200 | — | 一辺の格子数（関数既定 128） |
| `dx` | $\Delta x$ | 1 | — | 格子間隔（細胞間距離） |
| `dt` | $\Delta t$ | 0.02 | — | 時間刻み |
| `alpha` | $\alpha$ | 0.35 | — | 線形減衰率 |
| `r_star` | $r_{\ast}$ | 0.45 | — | 生成 $\nu$ の上限 |
| `n_steps` | — | 5000 | — | 積分ステップ数（関数既定 4000、環境変数 `KT_N_STEPS`） |
| `record_every` | — | 50 | — | 記録間隔（関数既定 40、環境変数 `KT_RECORD_EVERY`） |
| `seed` | — | 42, 43, 44 | — | Fig. 7 A/B/C の初期乱数（関数既定 42） |
| `ic_uniform01` | — | `True` | — | `[0,1)` 一様乱数初期値。`False`（関数既定）は `0.02*N(0,1)` |
| `K_preset` | $K$ | Fig. 7 A/B/C カーネル | — | 関数既定 `None` では平均ゼロの Mexican hat（`sigma_narrow=2`, `sigma_wide=8`, `inhib_weight=1.05`） |
| `max_interaction_distance` | — | 20 | — | Fig. 7 カーネルを打ち切る距離 |

`circular_conv2d` は NumPy 既定 FFT 正規化による巡回**和**であり、`dx**2` を掛けない。`main()` の `dx=1` では面積重みは 1。格子幅を変えて連続積分と比較する場合は `K_preset` に面積重みを含める必要がある。Fig. 7 カーネルは周期距離で構成し距離 20 より先をゼロとするが、平均は引かない。平均ゼロ化するのは補助カーネル関数である。

Fig. 7 C の `ampI=-4.93900170980374` はソースの注記どおり、表の積分値に合わせた調整値である。全係数が原著表の直接転記という説明は採用しない。

## 数理解析

非局所相互作用による Turing 型不安定と斑形成。カーネル形状が線形安定性と定常パターンのスケールに直結する。

## 出力

- `results/kt.png`: Fig. 7 A/B/C の 3 行 × **Kernel (x) / FT / Result** の 3 列。
- `results/kt.json`: 実効パラメータ・カーネル係数・seed・実行環境の記録。
- `KT_N_STEPS` または `KT_RECORD_EVERY` を既定から変えた短縮実行は `results/quick/` に分け、ギャラリー画像を上書きしない。

## 実行

```bash
cd python/1_continuous_scheme/1_4_nonlocal_term/kt
python3 kt.py
```

短縮実行（論文の定常パターン再現には使わない）: `KT_N_STEPS=100 KT_RECORD_EVERY=10 python3 kt.py`

| 環境変数 | 既定 | 意味 |
|---|---|---|
| `KT_N_STEPS` | `5000` | 積分ステップ数 |
| `KT_RECORD_EVERY` | `50` | 記録間隔 |
| `ATLAS_OUTPUT_DIR` | 未設定 | 指定するとそのディレクトリへ出力（共通モジュール `atlas_runtime` が読む） |


## 2D pattern stock
- 3種類の最終フレーム33%ずつ
