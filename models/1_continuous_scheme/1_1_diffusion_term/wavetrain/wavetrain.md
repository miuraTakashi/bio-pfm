# wavetrain — 1D 波列（3 変数反応拡散の離散時間マップ、周期境界で進行する波列）

> **原モデル**: Kawamura et al. (2021)。このページはその再実装と解説です（文献は出典の節を参照）。

![wavetrain の代表的な出力](figures/wavetrain.png)

対応スクリプト: [`wavetrain.py`](wavetrain.py)。移植元（補助）: `1.1.2.精子形成とWavetrain.nb` の 3 変数マップ（ノートブック In[30]）。

## モデルの導出（現象論）

精細管（seminiferous tubule）では精子形成の段階が管に沿って周期的に並び、時間とともに移動する波列（wavetrain）として観察される（Kawamura et al. 2021; Sugihara et al. 2026）。

- **現象**: 均一状態から有限波数・有限振動数のモードが成長し（波動不安定化）、一方向に進む周期波列が現れる。
- **仮説**: 自己活性化する $u$、拡散の速い抑制因子 $v$、$u+v$ を時間積分して両者を抑える遅い変数 $w$ の 3 成分。
- **構成**: 各成分の局所反応＋Fick 拡散（$u$ は弱い拡散 $d_u$、$v$ は拡散係数 1、$w$ は拡散なし）。
- 次節はこれをノートブックと同じ離散時間マップとして書いたもの。

## 支配方程式

周期境界上の 1 次元格子。離散ラプラシアン $\Delta_h l=(l_{i+1}+l_{i-1}-2l_i)/\Delta x^2$ を用い、1 ステップ:

$$
u \leftarrow u + \Delta t\bigl(0.6u - v + d_u \Delta_h u - w\bigr) - 0.2\thinspace u^3,
$$

$$
v \leftarrow v + \Delta t\bigl(1.5u - 2v + \Delta_h v - w\bigr),
$$

$$
w \leftarrow w + \Delta t\thinspace(u+v).
$$

- 立方項 $-0.2u^3$ は $\Delta t$ を掛けずに毎ステップ加える（ノートブックと同じ。連続極限の反応項としては $-(0.2/\Delta t)u^3$ に相当）。
- $d_u$ はコード中 `du_coeff`（既定 0.01）。
- **境界条件**: 周期境界（長さ $L=6.28\times4$）。
- **初期条件**: $u,v,w$ とも各格子点で独立な一様乱数 $[-0.01,0.01)$（`seed=42`）。

## 出典（原著・標準文献）

- Kawamura, M., Sugihara, K., Takigawa-Imamura, H., Ogawa, T., & Miura, T. (2021). Mathematical modeling of dynamic cellular association patterns in seminiferous tubules. *Bulletin of Mathematical Biology* **83**(4), 28. <https://doi.org/10.1007/s11538-021-00863-x>
- Sugihara, K., Sekisaka, A., Ogawa, T., & Miura, T. (2026). Segmented wavetrains and sites of reversal in the mouse seminiferous tubules. *Mathematical Biosciences* **396**, 109672. <https://doi.org/10.1016/j.mbs.2026.109672>
- 波列・進行波の一般理論: Cross, M. C., & Hohenberg, P. C. (1993). Pattern formation outside of equilibrium. *Reviews of Modern Physics* **65**(3), 851–1112. <https://doi.org/10.1103/RevModPhys.65.851>
- 本スクリプトの 3 変数形は **アトラス用の特定パラメータ化**であり、単一の生物学的実験論文との対応は主張しない。

## 数値計算スキーム

- **空間**: $n=L/\Delta x\approx 251$ 点の周期格子、`np.roll` による 3 点ラプラシアン。セル中心 $x_i=(i+1/2)\Delta x$。
- **時間**: 陽的オイラー型の離散マップ（上式）。$\Delta t=\Delta x^2/(4\thinspace d_v)=0.0025$（`dv` は拡散係数 1 の $v$ に対する陽解法の安定化スケール）。
- `record_every` ステップごとに $u$ を記録し、カイモグラフ・GIF・解析に使う。

## パラメータ一覧

`main()` → `simulate_wavetrain_nb()` の関数既定。

| 識別子 | 記号 | 既定値 | 単位 | 意味 |
|--------|------|--------|------|------|
| `domain_size` | $L$ | $6.28\times 4$ | — | 領域長 |
| `dx` | $\Delta x$ | 0.1 | — | 空間刻み |
| `dv` | $d_v$ | 1.0 | — | $\Delta t=(\Delta x^2/d_v)/4$ のスケール（$v$ の拡散係数 1 に対応） |
| （導出） `dt` | $\Delta t$ | 0.0025 | — | 時間刻み |
| `du_coeff` | $d_u$ | 0.01 | — | $u$ の拡散係数 |
| `amplitude` | — | 0.01 | — | 初期一様乱数の幅 |
| `n_steps` | — | 20000 | — | ステップ数（終端 $t=50$） |
| `record_every` | — | 40 | — | 記録間隔（ステップ） |
| `seed` | — | 42 | — | RNG シード |

## 数理解析

- 線形化（$u,v,w\approx 0$）した Fourier モード $k$ で、行列 $A(k)$ の成分は $A_{11}=0.6-d_u k^2$, $A_{12}=-1$, $A_{13}=-1$, $A_{21}=1.5$, $A_{22}=-2-k^2$, $A_{23}=-1$, $A_{31}=1$, $A_{32}=1$, $A_{33}=0$。$k\in[0,\pi/\Delta x]$ で固有値を計算し、実部最大の固有値（支配的モード）の **実部 / 虚部**を表示する。最不安定波数 $k_{\ast}$ は実部最大の $k$。
- 数値場 $u(x,t)$ の支配的モードから波数 $k_{\mathrm{num}}$、波長 $\lambda_{\mathrm{num}}$ を推定。
- 同モードの位相 $\phi(t)$ の線形フィット傾きから $\omega=-d\phi/dt$、位相速度 $c=\omega/k_{\mathrm{num}}$ を推定。

## 出力

- `results/wavetrain.png`: 数値可視化（カイモグラフ + 6 時刻のスナップショット）
- `results/wavetrain_analysis_dispersion.png`: 支配的モードの固有値の Re/Im vs $k$、最不安定 $k_{\ast}$ と数値 $k_{\mathrm{num}}$
- `results/wavetrain_analysis_wave.png`: 支配的モード位相・$\omega$・位相速度、$k_{\mathrm{num}}$ での 3 固有値
- `results/wavetrain.gif`: $u(x,t)$ のアニメーション（12 fps、最大 200 フレーム）

## 実行

```bash
cd python/1_continuous_scheme/1_1_diffusion_term/wavetrain
python3 wavetrain.py
```

環境変数は読まない。

## 2D pattern stock
- x-t plotを異なるシードで100%
