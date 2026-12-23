# Fisher–KPP 2D（中心刺激からの円形進行波面）

> **原モデル**: Fisher (1937); Kolmogorov, Petrovskii & Piskunov (1937)。このページはその再実装と解説です（文献は出典の節を参照）。

![fisher_2d の代表的な出力](figures/fisher_2d__d-2__field-u__case-radial-front.png)

対応スクリプト: [`fisher_2d.py`](fisher_2d.py)

1D の [`fisher_1d`](../fisher_1d/fisher_1d.md) と同型の **Fisher–KPP** 反応項を、正方形領域の **2 次元** に拡張したデモ。中心の円盤刺激から同心円状に広がる侵入前線を、拡散の半陰式スペクトル法で積分する。波速度の数値計測は行わない（1D 版で実施）。

## モデルの導出（現象論）

1D Fisher–KPP と同様、**拡散＋ロジスティック成長** から 2D 進行波が得られる。

- **仮説**: 等方拡散、均質環境（$r,K$ 一定）。
- **現象**: 円形 front の拡大、最小波速度の選択。
- 2D ラプラシアンを加えた次節の式へ。

## 支配方程式

$$
\frac{\partial u}{\partial t} = D \nabla^2 u + u(1-u).
$$

成長率 $r$ と環境収容力 $K$ は 1 に正規化している。

- **境界条件**: 周期境界（波がトーラス上を一周すると干渉する）。
- **初期条件**: 領域中心の円盤（半径 `stimulus_radius` セル）内で $u=1$、それ以外 $u=0$。外周に達するまではほぼ **同心円状の進行波面** が現れる。

## 出典（原著・標準文献）

[`fisher_1d.md`](../fisher_1d/fisher_1d.md) と同様。

- Fisher, R. A. (1937). The wave of advance of advantageous genes. *Annals of Eugenics*, 7(4), 355–369. <https://doi.org/10.1111/j.1469-1809.1937.tb02153.x>
- Kolmogorov, A. N., Petrovskii, I. G., & Piskunov, N. S. (1937). A study of the diffusion equation with increase in the amount of substance, and its application to a biological problem. *Bulletin of Moscow University, Mathematics and Mechanics*, 1(6), 1–26. Reprinted in *Selected Works of A. N. Kolmogorov*, Vol. 1, 242–270 (1991). <https://doi.org/10.1007/978-94-011-3030-1_38>

## 数値計算スキーム

- **空間**: $n\times n$ 格子、5 点ラプラシアン。周期境界は `rfft2` / `irfft2`（`norm="ortho"`）で実装し、乗数 `ku = 1/RFFT2(kernel)/n` で $(I-D\Delta t\thinspace L)^{-1}$ を適用（`fhn_excitable_media_2d` と同型）。
- **時間**: 反応項は陽的オイラー → $[0,1]$ にクリップ → 拡散を陰的に解く → 再度 $[0,1]$ にクリップ。
- 既定の実時間は $T = 500\times 0.08 = 40$。

## パラメータ一覧

既定値は `simulate_fisher_2d` の引数既定。`main()` は `n` と `n_steps` を環境変数から与える（既定は同じ値）。

| 識別子 | 記号 | 既定値 | 単位 | 意味 |
|--------|------|--------|------|------|
| `n` | $N$ | 256 | — | 格子一辺の点数（$N\times N$） |
| `D` | $D$ | 2.0 | — | 拡散係数 |
| `dx` | $\Delta x$ | 1.0 | — | 格子間隔 |
| `dt` | $\Delta t$ | 0.08 | — | 時間刻み |
| `n_steps` | — | 500 | — | ステップ数 |
| `stimulus_radius` | — | 6.0 | — | 初期円盤の半径（セル） |
| `n_snapshots` | — | 6 | — | PNG に並べるスナップショット数 |
| `gif_every` | — | `None`（`n_steps // 25`） | — | GIF フレームの記録間隔（ステップ） |

## 数理解析

1D と同じ線形化により、平面波面の最小波速度は $c_{\ast}=2\sqrt{D}$（既定 $D=2$ で $c_{\ast}\approx 2.83$）。円形波面は曲率の分だけ初期に遅れ、半径が大きくなると平面波の速度に近づく。コードでは速度の計測・比較は行わない。

## 出力

- `results/fisher_2d.png` — 複数時刻の $u$ スナップショット（横並び）
- `results/fisher_2d.gif` — $u$ のアニメーション（12 fps）

## 実行

```bash
cd python/1_continuous_scheme/1_1_diffusion_term/fisher/fisher_2d
python3 fisher_2d.py
```

| 環境変数 | 既定 | 意味 |
|----------|------|------|
| `FISHER_2D_N_STEPS` | 500 | 積分ステップ数 |
| `FISHER_2D_N` | 256 | 格子一辺の点数 |
| `FISHER_2D_GIF_EVERY` | 未設定（`n_steps // 25`、約 25 フレーム） | GIF フレームの記録間隔（ステップ） |

## 2D pattern stock
- 最終フレーム100%
