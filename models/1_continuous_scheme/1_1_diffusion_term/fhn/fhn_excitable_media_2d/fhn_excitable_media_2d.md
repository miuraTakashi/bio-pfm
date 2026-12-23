# 2D 興奮性媒質（FitzHugh–Nagumo＋拡散、螺旋波）

> **原モデル**: FitzHugh (1961); Nagumo, Arimoto & Yoshizawa (1962)。このページはその再実装と解説です（文献は出典の節を参照）。

![fhn_excitable_media_2d の代表的な出力](figures/fhn_excitable_media_2d__du-1p35__epsilon-0p1__beta-0p7__gamma-0p5__field-u__case-multi-spiral.png)

対応スクリプト: [`fhn_excitable_media_2d.py`](fhn_excitable_media_2d.py)。1D 進行パルスは [`fhn_excitable_media_1d`](../fhn_excitable_media_1d/fhn_excitable_media_1d.md)。拡散なしの FHN は [`fitz_hugh_nagumo.md`](../../../../0_ode/fitz_hugh_nagumo/fitz_hugh_nagumo.md)。

## モデルの導出（現象論）

1D 興奮性媒質と同型の **活性化–抑制子＋拡散** 仮説を 2 次元に拡張する。

- **現象**: スパイラル波・ターゲットパターン。
- **仮説**: $u$ の等方拡散、$v$ は局所のみ；FHN 型局所反応。
- 2D ラプラシアンを加えた次節の系が、興奮性波の最小連続モデル。

## 支配方程式

$$
\frac{\partial u}{\partial t} = D_u \nabla^2 u + u - \frac{u^3}{3} - v,\qquad
\frac{\partial v}{\partial t} = \varepsilon\thinspace(u + \beta - \gamma v).
$$

- **境界条件**: 周期境界（FFT）。
- **初期条件**: 静止状態 $(u_{\mathrm{rest}},v_{\mathrm{rest}})$ に帯域制限ホワイトノイズを加える。

## 出典（原著・標準文献）

- FitzHugh, R. (1961). Impulses and Physiological States in Theoretical Models of Nerve Membrane. *Biophysical Journal*, 1(6), 445–466. <https://doi.org/10.1016/S0006-3495(61)86902-6>
- Nagumo, J., Arimoto, S., & Yoshizawa, S. (1962). An active pulse transmission line simulating nerve axon. *Proceedings of the IRE*, 50(10), 2061–2070. <https://doi.org/10.1109/JRPROC.1962.288235>
- 反応–拡散での螺旋波の数学: Winfree, A. T. (1980). *The Geometry of Biological Time*. Springer. <https://doi.org/10.1007/978-3-662-22492-2>（総説的）

## 数値計算スキーム

- $u$ の拡散: **半陰的**スペクトル法（実 FFT、`build_diffusion_multiplier_rfft2`）。
- 反応項・$v$ 方程式: **陽的オイラー**。
- 初期条件: 帯域制限ホワイトノイズ（多数の螺旋シード）。

## パラメータ一覧

| 識別子 | 記号 | 既定値 | 単位 | 意味 |
|--------|------|--------|------|------|
| `n` | $N$ | 384 | — | 格子一辺の点数（$N\times N$） |
| `Du` | $D_u$ | 1.35 | — | $u$ の拡散係数 |
| `dx` | $\Delta x$ | 1.0 | — | 格子間隔 |
| `dt` | $\Delta t$ | 0.06 | — | 時間刻み |
| `n_steps` | — | 10000 | — | ステップ数（実時間 $T=600$） |
| `eps` | $\varepsilon$ | 0.1 | — | $v$ の時間スケール比 |
| `beta` | $\beta$ | 0.7 | — | $v$ 方程式の定数項 |
| `gamma` | $\gamma$ | 0.5 | — | $v$ の自己減衰係数 |
| `noise_blur_sigma` | — | 4.5 | — | 初期ノイズのガウス平滑幅（格子単位） |
| `noise_u_amplitude` | — | 0.52 | — | 初期ノイズの $u$ 振幅 |
| `noise_v_amplitude` | — | 0.34 | — | 初期ノイズの $v$ 振幅 |
| `n_snapshots` | — | 5 | — | PNG 用スナップショット数 |
| `rng` | — | `default_rng(7)` | — | 初期ノイズの乱数生成器 |

## 数理解析

- 拡散なし平衡はコード内 Newton 法（`compute_rest_state`）で求める。螺旋波の存在・安定性は **数値実験ベース**。

## 出力

- `results/fhn_excitable_media_2d.png` — 複数時刻の $u,v$ スナップショット
- `results/fhn_excitable_media_2d.gif` — $u$ のアニメーション（フレーム間隔・fps は環境変数で調整可、[実行](#実行) 参照）

## 実行

```bash
cd python/1_continuous_scheme/1_1_diffusion_term/fhn/fhn_excitable_media_2d
python3 fhn_excitable_media_2d.py
```

| 環境変数 | 既定 | 意味 |
|----------|------|------|
| `FHN_EXCITABLE_MEDIA_2D_GIF_EVERY` | 未設定（`n_steps // 50` = 200 ステップ） | GIF フレームの記録間隔（ステップ） |
| `FHN_EXCITABLE_MEDIA_2D_GIF_FPS` | 10 | GIF の fps |

## 2D pattern stock
- 異なるシードでの最終フレーム 100 %
