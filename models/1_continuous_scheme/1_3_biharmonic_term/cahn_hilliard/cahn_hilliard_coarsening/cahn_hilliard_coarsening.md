# Cahn–Hilliard 1D + 2D（スピノーダル分解による相分離と粗化）

> **原モデル**: Cahn & Hilliard (1958)。このページはその再実装と解説です（文献は出典の節を参照）。

![cahn_hilliard_coarsening の代表的な出力](figures/cahn_hilliard_coarsening__u_mean-0p2__epsilon-0p5__field-phi__case-spinodal.png)

対応スクリプト:

| スクリプト | 内容 |
|------------|------|
| [`cahn_hilliard_coarsening.py`](cahn_hilliard_coarsening.py) | スピノーダル / 非スピノーダル 2 ケース |
| [`cahn_hilliard_uniform_supply.py`](cahn_hilliard_uniform_supply.py) | 均一供給付き 2D 変種（総量が増加し、平均がスピノーダル帯に入ると相分離） |

移植元: `1.1.4.Cahn-Hilliard.nb`

## モデルの導出（現象論）

- **現象**: 二成分流体の **相分離** とドメインの **粗化**（界面エネルギー最小化）。
- **仮説**: 秩序変数 $u$、化学ポテンシャル $\mu=-\varepsilon^2\nabla^2 u - f(u)$、$f(u)=u-u^3$；移動度 $M$。
- **保存則**: $\partial_t u = M\nabla^2\mu$（質量保存）。
- スピノーダル分解は $|\langle u\rangle_0| \lt 1/\sqrt{3}$ で不安定帯が開く。

## 支配方程式

$$
\frac{\partial u}{\partial t} = M \nabla^2 \mu,\qquad
\mu = -\varepsilon^2 \nabla^2 u - (u - u^3).
$$

周期境界（1D: 長さ $n\Delta x$、2D: $n\times n$ 格子）。初期条件は $u=\langle u\rangle_0+A\thinspace\xi$（$\xi\sim N(0,1)$ の格子ごとの独立乱数、2D はシード `seed+1`）。

### 均一供給付き変種（`cahn_hilliard_uniform_supply.py`）

組成 $c\in[0,1]$ を 2 相 $c=0,1$ とする二井戸自由エネルギー $g(c)=\tfrac12 c^2(1-c)^2$ を用い（本節では $u$ 用の $f(u)=u-u^3$ と区別して $g$ と書く）、空間一様な供給 $S_0$ を加える:

$$
\frac{\partial c}{\partial t} = M\nabla^2\mu + S_0,\qquad
\mu = g'(c)-\varepsilon^2\nabla^2 c,\qquad
g'(c)=c-3c^2+2c^3 .
$$

平均は $\langle c\rangle(t)=\langle c\rangle_0+S_0 t$ で増加する。スピノーダル帯は $g''(c)=1-6c+6c^2\lt 0$、すなわち $(3-\sqrt3)/6\approx 0.211 \lt c \lt (3+\sqrt3)/6\approx 0.789$。各ステップ前に振幅 `thermal_noise_amp` の白色ノイズを $c$ に加え、平均が帯に入った時点で相分離が起こるよう種を与え続ける（ノイズは $\sqrt{\Delta t}$ でスケールしない単純な加算）。初期値は $c=\langle c\rangle_0+A\thinspace\xi$（$\langle c\rangle_0=0$）、周期境界。

## 出典（原著・標準文献）

- Cahn, J. W., & Hilliard, J. E. (1958). Free energy of a nonuniform system. I. Interfacial free energy. *The Journal of Chemical Physics*, 28(2), 258–267. <https://doi.org/10.1063/1.1744102>
- **Mathematica**: 上記 `1.1.4.Cahn-Hilliard.nb`

### 公開実装との類似（コード出典の注記）

本スクリプトは Mathematica ノートを参考に、アトラス内の FFT 半陰式（`phase_field_branching.py` と同系）で再実装したものであり、下記リポジトリのソースを転載したものではない。線形 $k^4$ 項を陰的、非線形 $f(u)$ を陽的にするスペクトル更新は標準手法で、公開実装と式が近い。

- Soares, E. *PyCahnHilliard*（擬スペクトル半陰式）: <https://github.com/elvissoares/PyCahnHilliard>

## 数値計算スキーム

- **時間・空間**: 半陰式スペクトル・オイラー。線形項 $\varepsilon^2 k^4$ を陰的、非線形 $f(u)$ を陽的に扱う:

$$
\hat u^{n+1}=\frac{\hat u^n+\Delta t\thinspace M k^2\thinspace\widehat{f(u^n)}}{1+\Delta t\thinspace M\varepsilon^2 k^4}.
$$

- 実数場なので `rfft` / `rfft2`（`norm="ortho"`）を使用。$k^2$ は角波数の二乗。$k=0$ モードは更新されないので平均 $\langle u\rangle$ は保存される。
- 1D・2D を同一パラメータで並べて計算（`run_case`）。`run_case` は `u_mean` がスピノーダル帯の内外どちらにあるかを検査し、想定と違えば停止する。
- 均一供給変種も同じ半陰式で、$\Delta t\thinspace S_0$ を陽的に加える。

## パラメータ一覧

### `cahn_hilliard_coarsening.py`

`main()` の設定（関数 `simulate_cahn_hilliard_1d/2d` の既定は `n=100`, `u_mean=0.35`, `noise_amp=0.05`, `save_every=n_steps//4` で、`main()` とは異なる）。

| 識別子 | 記号 | 既定値 | 単位 | 意味 |
|--------|------|--------|------|------|
| `n` | $n$ | 128 | — | 格子数（1D は $n$ 点、2D は $n\times n$） |
| `e` | $\varepsilon$ | 0.5 | — | 界面幅パラメータ |
| `M` | $M$ | 1.0 | — | 移動度 |
| `dx` | $\Delta x$ | 1.0 | — | 格子間隔 |
| `dt` | $\Delta t$ | 0.005 | — | 時間刻み |
| `n_steps` | — | 120000 | — | ステップ数（$T=600$） |
| `u_mean` | $\langle u\rangle_0$ | 0.20 / 0.70 | — | 平均組成（スピノーダル / 非スピノーダル） |
| `noise_amp` | $A$ | 0.03 | — | 初期ノイズ振幅 |
| `seed` | — | 42 | — | 乱数シード（2D は `seed+1`） |
| `save_every` | — | 2000 | — | スナップショット間隔（ステップ） |

### `cahn_hilliard_uniform_supply.py`

`simulate_uniform_supply()` の既定値（`main()` は引数なしで呼ぶ）。

| 識別子 | 記号 | 既定値 | 単位 | 意味 |
|--------|------|--------|------|------|
| `n` | $n$ | 128 | — | 格子数（$n\times n$） |
| `eps` | $\varepsilon$ | 0.6 | — | 界面幅パラメータ |
| `M` | $M$ | 1.0 | — | 移動度 |
| `dx` | $\Delta x$ | 1.0 | — | 格子間隔 |
| `dt` | $\Delta t$ | 0.01 | — | 時間刻み |
| `n_steps` | — | 90000 | — | ステップ数（$T=900$） |
| `save_every` | — | 1500 | — | スナップショット間隔（ステップ） |
| `c_mean0` | $\langle c\rangle_0$ | 0.0 | — | 初期平均 |
| `noise_amp` | $A$ | 0.02 | — | 初期ノイズ振幅 |
| `thermal_noise_amp` | — | $5\times10^{-4}$ | — | 毎ステップ加える白色ノイズ振幅 |
| `source_rate` | $S_0$ | $4\times10^{-4}$ | — | 一様供給率（$T$ で平均は約 0.36 増加） |
| `seed` | — | 7 | — | 乱数シード |

## 出力

- `results/cahn_hilliard_coarsening_spinodal.png`, `results/cahn_hilliard_coarsening_spinodal.gif` — 上段 1D プロファイル、下段 2D 場（代表 5 時刻）と 2D の時系列 GIF
- `results/cahn_hilliard_coarsening_non_spinodal.png`, `results/cahn_hilliard_coarsening_non_spinodal.gif` — 同、非スピノーダル例
- `results/cahn_hilliard_coarsening.png`, `results/cahn_hilliard_coarsening.gif` — スピノーダル例のコピー（モデル代表図。`main()` の最後に複製）
- `results/cahn_hilliard_coarsening_uniform_supply.png`, `results/cahn_hilliard_coarsening_uniform_supply.gif` — 均一供給変種（別スクリプト）。上段は瞬間平均からのゆらぎ $c-\langle c\rangle$、下段は $\langle c\rangle(t)$ とスピノーダル帯の境界

## 実行

```bash
cd python/1_continuous_scheme/1_3_biharmonic_term/cahn_hilliard/cahn_hilliard_coarsening
python3 cahn_hilliard_coarsening.py
python3 cahn_hilliard_uniform_supply.py
```


## 2D pattern stock
- 異なる初期分布で、終了時刻 $T$ に対し $0.33T$, $0.66T$, $T$ の3点を33%ずつ
