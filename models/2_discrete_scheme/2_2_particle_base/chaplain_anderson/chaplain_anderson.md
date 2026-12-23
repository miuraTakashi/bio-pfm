# Chaplain–Anderson（2D 血管新生：バイアス付きランダムウォーク＋分枝）

> **原モデル**: Anderson & Chaplain (1998)。このページはその再実装と解説です（文献は出典の節を参照）。

![chaplain_anderson の代表的な出力](figures/chaplain_anderson__chemotaxis-0p006__branch_prob-0p008__field-vessel_path__case-angiogenic-network.png)

**同梱スクリプト**: [`chaplain_anderson.py`](chaplain_anderson.py)

Anderson & Chaplain (1998) の **腫瘍誘導血管新生（tumour-induced angiogenesis）の離散モデル** を、極端に簡略化したデモ。約 10 本の血管スプラウト先端（内皮 tip cell）が、$+x$ 方向への走化性バイアスを受けながらランダムウォークし、一定確率で分枝する。

**この実装のスコープ**:

- 再現する: 走化性バイアス付きの先端移動と確率的分枝による **樹状の血管網パターン**。
- 再現しない: 腫瘍血管新生因子（TAF）濃度場 $c$ とフィブロネクチン場 $f$ の連続 PDE、haptotaxis、吻合（anastomosis）、格子上の 5 点移動確率。**走化性バイアスは TAF 勾配ではなく定数（常に $+x$ 方向）** であり、連続場は一切解かない。

## モデルの導出（現象論）

- **観察する現象**: 腫瘍が分泌する血管新生因子（TAF）に向かって、親血管から内皮細胞のスプラウトが伸び、分枝しながら腫瘍へ到達する。
- **仮説・近似**: スプラウトの伸長は先端の内皮 tip cell の運動で決まり、その後ろに血管が残る（軌跡＝血管）。先端はランダム運動＋走化性（TAF 勾配方向への偏り）で動く。原著の離散モデルは連続 PDE の離散化から先端の移動確率を作るが、本デモでは TAF 勾配を **一様・一定** と仮定し、偏りを $+x$ 方向の定数ドリフト $\chi$ に置き換える。
- **分枝**: 先端は毎ステップ一定確率 $p$ で新しい先端を生む（原著では先端の年齢・局所 TAF 濃度に依存するが、本デモは定数）。
- **最終形**: 等方ランダムステップ＋定数ドリフト＋確率的分枝という次節の離散更新則になる。連続極限は移流–拡散–増殖方程式（後述「数理解析」）。

## 離散モデル

各分枝（血管）$b$ は点列 $\{\mathbf{x}_b(0),\mathbf{x}_b(1),\dots\}$ で、先端 $\mathbf{x}_b=(x_b,y_b)$ のみが動く。

**初期条件**: $n_{\mathrm{init}}=10$ 本。$i=1,\dots,10$ について $\mathbf{x}_i(0)=(0,\thickspace0.1\thinspace i+0.1\thinspace U_i)$、$U_i\sim\mathrm{Uniform}[0,1)$（左端 $x=0$ に縦に並ぶ。$y_0$ は $[0.1,1.1)$ に入るため一部は描画範囲 $[0,1]^2$ の外から出発する）。

**先端の移動**（全分枝について毎ステップ）:

$$
\theta\sim\mathrm{Uniform}[0,2\pi),\qquad
x_b \leftarrow x_b+\chi+s\cos\theta,\qquad
y_b \leftarrow y_b+s\sin\theta
$$

ここで $s$ はランダムステップ振幅（`step_size`）、$\chi$ は $+x$ 方向の走化性バイアス（`chemotaxis`）。

**分枝**: 移動後、確率 $p$（`branch_prob`）で、かつ総分枝数が `max_branches` 未満なら、新しい分枝 $[\mathbf{x}_b,\thickspace\mathbf{x}_b+s(\cos\phi,\sin\phi)]$（$\phi\sim\mathrm{Uniform}[0,2\pi)$）を追加する。新分枝は次ステップから移動する。

**境界**: なし（無限平面。描画のみ $[0,1]^2$ に切り取る）。分枝の停止・吻合・消滅はない。

## 出典（原著・標準文献）

- Anderson, A. R. A., & Chaplain, M. A. J. (1998). Continuous and discrete mathematical models of tumor-induced angiogenesis. *Bulletin of Mathematical Biology*, 60(5), 857–899. <https://doi.org/10.1006/bulm.1998.0042>

### アトラス内（移植元）

- Mathematica ノート: `Mathematica/2_discrete_scheme/2_2_particle_base/chaplain_anderson/ChaplainAnderson.nb`

## 数値計算スキーム

- 時間: 離散ステップ（$\Delta t=1$）を `n_steps` 回。全分枝を逐次更新し、そのステップで生じた新分枝は末尾にまとめて追加。
- 乱数: `numpy.random.default_rng(seed)`。
- 存在確率の評価: 各サンプルの軌跡を $120\times120$ 格子に線分補間して占有（0/1）を作り（`branches_to_occupancy`）、10 サンプル平均を実測存在確率とする。

## パラメータ一覧

`simulate_chaplain_anderson` の既定値（`main()` もこの値で呼ぶ。`history_stride` のみ異なる）。

| 識別子 | 記号 | 既定値 | 単位 | 意味 |
|--------|------|--------|------|------|
| `n_init` | $n_{\mathrm{init}}$ | 10 | — | 初期分枝数（左端の出発点数） |
| `step_size` | $s$ | 0.01 | — | ランダムステップ振幅 |
| `chemotaxis` | $\chi$ | 0.006 | — | $+x$ 方向の一定バイアス（1 ステップあたりの変位） |
| `branch_prob` | $p$ | 0.008 | — | 1 ステップあたりの分枝確率 |
| `n_steps` | — | 300 | — | ステップ数 |
| `max_branches` | — | 200 | — | 総分枝数の上限 |
| `seed` | — | 42 | — | 乱数シード（サンプルタイルは `100+i`） |
| `history_stride` | — | 4（`main()` では 5） | — | GIF 用スナップショット間隔 |

スクリプト先頭 docstring の値（`chemotaxis = 0.01`、`p = 0.01`、`n_steps = 200`）は移植元ノートの値で、関数既定値とは異なる。

## 数理解析

`analytic_presence_probability` で、離散ランダムウォークの連続極限

$$
\frac{\partial\rho}{\partial t}+v\frac{\partial\rho}{\partial x}=D\nabla^2\rho+\lambda\rho,\qquad
v=\chi,\quad D=\frac{s^2}{4},\quad \lambda=\ln(1+p)
$$

を点源（$y_0=0.1\thinspace i+0.05$、$i=1,\dots,10$）の Green 関数で表し、$t\in[10^{-3},\thinspace n_{\mathrm{steps}}]$ で時間積分した強度 $\Phi$ を

$$
P_{\mathrm{exist}}=1-\exp(-c\thinspace\Phi)
$$

で存在確率に変換する。係数 $c$ は、空間平均が実測存在確率の平均と一致するよう二分探索で較正する（1 パラメータのフィット）。$D=s^2/4$ は $\mathrm{Var}(s\cos\theta)=s^2/2$ と 2D の $\langle\Delta x^2\rangle=2D$ から。

## 出力

- `results/chaplain_anderson.png` — seed 42 の最終血管網
- `results/chaplain_anderson.gif` — 成長アニメーション（5 ステップごと）
- `results/chaplain_anderson_samples.png` — seed 100–109 の 10 サンプルのタイル
- `results/chaplain_anderson_probability_comparison.png` — 実測存在確率・解析近似・差分・$x$ プロファイル比較

## 実行

```bash
cd python/2_discrete_scheme/2_2_particle_base/chaplain_anderson
python3 chaplain_anderson.py
```

## 2D pattern stock
- 走化性の強さ（現在、現在の1/2）と分裂頻度（現在、現在の倍）の2×2の4種を25%ずつ
