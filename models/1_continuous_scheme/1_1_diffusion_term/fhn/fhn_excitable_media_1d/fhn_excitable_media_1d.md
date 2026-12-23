# 1D 興奮性媒質（FitzHugh–Nagumo＋拡散、進行パルス）

> **原モデル**: FitzHugh (1961); Nagumo, Arimoto & Yoshizawa (1962)。このページはその再実装と解説です（文献は出典の節を参照）。

![fhn_excitable_media_1d の代表的な出力](figures/fhn_excitable_media_1d_numerical.png)

対応スクリプト: [`fhn_excitable_media_1d.py`](fhn_excitable_media_1d.py)。拡散なしの FHN（位相平面・Hopf 分岐・閾値）は [`fitz_hugh_nagumo.md`](../../../../0_ode/fitz_hugh_nagumo/fitz_hugh_nagumo.md)。

[`fhn_excitable_media_2d`](../fhn_excitable_media_2d/fhn_excitable_media_2d.md) と同型の FHN 反応・平衡の取り方に対し、空間は 1 次元・**t=0 で領域中央にガウス刺激**を与え、周期境界上で左右に分かれて進むパルス対を誘起する。

## モデルの導出（現象論）

心筋・神経など **興奮性媒質** では、閾値超えの活性化変数 $u$ と遅い抑制 $v$ が **進行パルス** を担う。

- **仮説**: 局所ダイナミクスは FitzHugh–Nagumo 型（立方 $u$ 非線形＋線形 $v$）。
- **拡散**: 速い変数 $u$ のみ Fick 拡散 $D_u u_{xx}$（$v$ は局所）。
- **保存則**: $u$ の拡散フラックス $J=-D_u \partial_x u$ を連続の式に代入 → 次節の RD。

## 支配方程式

$$
\frac{\partial u}{\partial t} = D_u \frac{\partial^2 u}{\partial x^2} + u - \frac{u^3}{3} - v,\qquad
\frac{\partial v}{\partial t} = \varepsilon\thinspace(u + \beta - \gamma v).
$$

- **境界条件**: 周期境界。
- **初期条件**: 一様静止状態 $(u_{\mathrm{rest}},v_{\mathrm{rest}})$ に中央のガウス刺激（振幅 3.2）と微小ノイズを加える。

## 出典（原著・標準文献）

- FitzHugh, R. (1961). Impulses and physiological states in theoretical models of nerve membrane. *Biophysical Journal*, 1(6), 445–466. <https://doi.org/10.1016/S0006-3495(61)86902-6>
- Nagumo, J., Arimoto, S., & Yoshizawa, S. (1962). An active pulse transmission line simulating nerve axon. *Proceedings of the IRE*, 50(10), 2061–2070. <https://doi.org/10.1109/JRPROC.1962.288235>
- 興奮性媒質の進行波: 総説的に Murray, J. D. (2003). *Mathematical Biology II: Spatial Models and Biomedical Applications* (3rd ed.). Springer. <https://doi.org/10.1007/b98869>

## 数値計算スキーム

- $u$ の拡散: **半陰的**スペクトル法（周期 3 点ラプラシアンを `fft` / `ifft` で逆算、`build_diffusion_multiplier_fft1d`）。`norm='ortho'` の `rfft` で除算するとスケールが合わず構造が潰れるため、標準 `fft(kern)` の固有値で除算する。
- 反応項・$v$ 方程式: **陽的オイラー**（2D 版と同順序）。
- 初期条件: 一様静止状態に中央のガウス上乗せ（`initial_center_stimulus`）。
- 可視化: $u(x,t)$ のカイモグラフと、複数時刻の $u(x)$ プロファイル。既定の実時間は **$T=200$**（`n_steps * dt`）。

## パラメータ一覧

| 識別子 | 記号 | 既定値 | 単位 | 意味 |
|--------|------|--------|------|------|
| `nx` | $N_x$ | 640 | — | 格子点数 |
| `Du` | $D_u$ | 1.2 | — | $u$ の拡散係数 |
| `dx` | $\Delta x$ | 1.0 | — | 格子間隔 |
| `dt` | $\Delta t$ | 0.1 | — | 時間刻み |
| `n_steps` | — | 2000 | — | ステップ数（`main` では `t_end=200` から算出、実時間 $T=200$） |
| `record_every` | — | 10 | — | カイモグラフ用の記録間隔（ステップ） |
| `eps` | $\varepsilon$ | 0.1 | — | $v$ の時間スケール比 |
| `beta` | $\beta$ | 0.7 | — | $v$ 方程式の定数項 |
| `gamma` | $\gamma$ | 0.5 | — | $v$ の自己減衰係数 |
| `ic_seed` | — | 0 | — | 初期ノイズ（振幅 $10^{-5}$）の乱数シード |

## 数理解析

- フロント部を inhibitor 固定（`v ≈ v_rest`）の Nagumo 近似で扱い、
  $$
  u_t = D_u u_{xx} - \frac13 (u-r_1)(u-r_2)(u-r_3)
  $$
  に対する速度近似
  $$
  c_{\mathrm{ana}} \approx \sqrt{D_u/6}\thinspace(r_1+r_3-2r_2)
  $$
  （$r_i$ は $u-u^3/3-v_{rest}=0$ の実根）を用いる。
- 数値側は $u=0$ の右向きフロント交差位置 $x_f(t)$ を追跡し、線形フィット傾き
  $c_{\mathrm{num}}$ を推定。

## 出力

- `results/fhn_excitable_media_1d_numerical.png` — カイモグラフ $u(x,t)$ と複数時刻のプロファイル
- `results/fhn_excitable_media_1d_analysis.png` — フロント速度の数値 $c_{\mathrm{num}}$ と解析近似 $c_{\mathrm{ana}}$ の比較

## 実行

```bash
cd python/1_continuous_scheme/1_1_diffusion_term/fhn/fhn_excitable_media_1d
python3 fhn_excitable_media_1d.py
```

- 拡散なし平衡は `compute_rest_state`（Newton 法）。進行パルスの速度・形状は **数値実験ベース**。
