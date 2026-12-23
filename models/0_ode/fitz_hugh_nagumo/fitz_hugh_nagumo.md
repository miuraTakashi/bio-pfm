# FitzHugh–Nagumo（拡散なし 2 変量 ODE・興奮性と振動）

> **原モデル**: FitzHugh (1961); Nagumo, Arimoto & Yoshizawa (1962)。このページはその再実装と解説です（文献は出典の節を参照）。

| スクリプト | 内容 |
|------------|------|
| [`fitz_hugh_nagumo.py`](fitz_hugh_nagumo.py) | 主デモ: 興奮型（$I=0$）と振動型（$I=0.5$）の位相平面・時系列 |
| [`fitz_hugh_nagumo_canard.py`](fitz_hugh_nagumo_canard.py) | 補助: 準閾値・カナード・亜臨界 Hopf の数値確認（「カナード現象」節） |

パラメータ表はソースの既定値に準拠（変更時はコードと併せて更新してください）。興奮性の型の整理（T1–T4）は `excitable_system_classification.md` を参照。FHN 型の反応項に空間拡散を加えた版（記号・パラメータの置き方は異なる）は [1D 興奮性媒質（進行パルス）](../../1_continuous_scheme/1_1_diffusion_term/fhn/fhn_excitable_media_1d/fhn_excitable_media_1d.md) と [2D 興奮性媒質（螺旋波）](../../1_continuous_scheme/1_1_diffusion_term/fhn/fhn_excitable_media_2d/fhn_excitable_media_2d.md)。

## モデルの導出（現象論）

神経膜では、膜電位 $v$ の立ち上がりと回復変数 $w$（ナトリウム不活性化・カリウム活性化などの縮約）が **興奮性**（閾値超えでスパイク）または **振動** を示す。

- **仮説**: 膜電流を $v$ の立方非線形（立ち上がり・リフラクトリー）と $w$ の線形減衰で表す。
- **近似**: 空間拡散なし（単一コンパートメント）。外部電流 $I$ で興奮性を制御。
- 上記を時間発展則として書けば、次節の 2 変量 ODE が得られる（電気生理の **興奮性メディア** の最小理想化）。

## 支配方程式

電気生理の縮約モデル（拡散なし）:

$$
\frac{dv}{dt} = v - \frac{v^3}{3} - w + I,\qquad
\frac{dw}{dt} = \frac{v + a - b\thinspace w}{\tau}.
$$

初期条件は平衡点 $(v^{\ast},w^{\ast})$ から $v$ だけをずらした点 $(v^{\ast}+\delta v,\ w^{\ast})$（$\delta v$ は `v_perturb`）。

## 出典（原著・標準文献）

- FitzHugh, R. (1961). Impulses and physiological states in theoretical models of nerve membrane. *Biophysical Journal*, 1(6), 445–466. <https://doi.org/10.1016/S0006-3495(61)86902-6>
- Nagumo, J., Arimoto, S., & Yoshizawa, S. (1962). An active pulse transmission line simulating nerve axon. *Proceedings of the IRE*, 50(10), 2061–2070. <https://doi.org/10.1109/JRPROC.1962.288235>
- 総説・教科書的整理: Izhikevich, E. M. (2007). *Dynamical Systems in Neuroscience: The Geometry of Excitability and Bursting* (FIT 型モデルの文脈). MIT Press. <https://doi.org/10.7551/mitpress/2526.001.0001>
- **Mathematica（移植元）**: `FitzHughNagumo.nb`

### 公開実装との類似（コード出典の注記）

本スクリプトは上記 Mathematica ノートからの移植であり、下記のソースを転載したものではない。立方非線形 $v-v^3/3-w+I$ の位相平面デモは教育用コードで頻出する。$a=0.7$, $b=0.8$, $\tau=10$ は FitzHugh の標準パラメータである。

- Gerstner, W., et al. *neuronaldynamics-exercises* `fitzhugh_nagumo`（位相平面。反応項の係数配置は本実装と異なる）: <https://neuronaldynamics-exercises.readthedocs.io/en/latest/_modules/neurodynex/phase_plane_analysis/fitzhugh_nagumo.html>

## 数値計算スキーム

- **時間**: 陽的オイラー（`run_euler`）。
- **平衡点**: $v - v^3/3 + I = (v+a)/b$ を Newton 法で解き、対応する $w$ を算出。

## パラメータ一覧

| 識別子 | 記号 | 既定値 | 単位 | 意味 |
|--------|------|--------|------|------|
| `a` | $a$ | 0.7 | — | $w$-ヌルクライン $w=(v+a)/b$ の位置を決める定数（$v$ 軸と $v=-a$ で交わる）。平衡点の位置、ひいては興奮性か振動かの境界を左右する |
| `b` | $b$ | 0.8 | — | $w$ の自己減衰の強さ。$w$-ヌルクラインの傾きは $1/b$。$b\lt 1$ では平衡点が 1 個に限られる（$v$-ヌルクラインの最大傾き 1 より急） |
| `tau` | $\tau$ | 10.0 | — | 回復変数 $w$ の時間スケール（$v$ に対する遅さ）。$\tau\gg1$ ほど slow–fast 分離が強く、スパイク・緩和振動の形が鋭くなる |
| `dt` | $\Delta t$ | 0.01 | — | 時間刻み |
| `configs[].I` | $I$ | 0.0 / 0.5 | — | 外部電流（興奮 vs 振動） |
| `configs[].sim_length` | — | 100 / 200 | — | シミュレーション長（時間単位） |
| `configs[].trajectories[].v_perturb` | $\delta v$ | 0.8, 0.12（$I=0$）/ 0.1（$I=0.5$） | — | 平衡点からの $v$ 摂動 |

`fitz_hugh_nagumo_canard.py` はモジュール定数 `A, B = 0.7, 0.8` を使い、$\tau=10$, $100$ と $I$ を走査する（「カナード現象」節）。

## 数理解析

### ヌルクライン（nullcline）

**ヌルクライン**（nullcline）は、どちらか一方の時間微分がゼロになる $v$–$w$ 平面上の曲線。軌道の向きを読む目安になる（用語: `GLOSSARY.md`）。

| 曲線 | 条件 | 式（$w$ を $v$ の関数） | 図での表示 |
|------|------|-------------------------|------------|
| **$v$-ヌルクライン** | $\dot v = 0$ | $w = v - v^3/3 + I$ | 赤破線（`v-nullcline`） |
| **$w$-ヌルクライン** | $\dot w = 0$ | $w = (v+a)/b$ | 緑破線（`w-nullcline`） |

- **$v$-ヌルクライン**は $v$ について 3 次曲線（N 字型）。外部電流 $I$ を増やすと **上方向に平行移動**する。
- **$w$-ヌルクライン**は傾き $1/b$ の **直線**（本デモでは $b=0.8$ で緩やかな上り）。

**流れの向き（直感）**

- $v$-ヌルクラインの**上**（同じ $v$ で $w$ が大きい）では $\dot v = v - v^3/3 - w + I < 0$ → $v$ は減少。
- $v$-ヌルクラインの**下**では $\dot v > 0$ → $v$ は増加。
- $w$-ヌルクラインの**上**では $\dot w = (v+a-bw)/\tau < 0$ → $w$ は減少。
- $w$-ヌルクラインの**下**では $\dot w > 0$ → $w$ は増加。

4 領域の組み合わせで、平衡点近傍では螺旋状に平衡点へ入る（安定焦点）か、外へ回り出す（不安定焦点）かが決まる。$I=0$ の興奮性では、平衡点は線形安定だが、$v$-ヌルクラインの「外側」へ大きく飛び出した軌道だけが $v$ を一気に増やす **スパイク** になりうる。

### 平衡点

上記 2 本のヌルクラインの **交点** $(v^{\ast}, w^{\ast})$ が平衡点。$w^{\ast} = (v^{\ast}+a)/b$ として、$v^{\ast}$ は

$$
v^{\ast} - \frac{(v^{\ast})^3}{3} + I = \frac{v^{\ast}+a}{b}
$$

を満たす（コードでは Newton 法、`find_fixed_point`）。

### 線形化とヤコビアン（Jacobian）

平衡点 $(v^{\ast}, w^{\ast})$ 付近では、ベクトル場 $(\dot v, \dot w) = (f(v,w), g(v,w))$ を一次項まで展開する。**ヤコビアン** $J$ は、その線形部分の係数行列（用語: `GLOSSARY.md`）。

$$
f(v,w) = v - \frac{v^3}{3} - w + I,\qquad
g(v,w) = \frac{v + a - b\thinspace w}{\tau}.
$$

$\delta v = v - v^{\ast}$, $\delta w = w - w^{\ast}$ とすると $\dot{\boldsymbol{\delta}} \approx J\thinspace\boldsymbol{\delta}$（$\boldsymbol{\delta}=(\delta v,\delta w)^\mathsf{T}$）。成分は偏微分で

$$
J_{11} = \frac{\partial f}{\partial v}\Big|_{\ast} = 1 - (v^{\ast})^2,\quad
J_{12} = \frac{\partial f}{\partial w}\Big|_{\ast} = -1,
$$
$$
J_{21} = \frac{\partial g}{\partial v}\Big|_{\ast} = \frac{1}{\tau},\quad
J_{22} = \frac{\partial g}{\partial w}\Big|_{\ast} = -\frac{b}{\tau}.
$$

まとめると

$$
J = \begin{pmatrix} 1 - (v^{\ast})^2 & -1 \\ 1/\tau & -b/\tau \end{pmatrix}.
$$

**各成分の意味（直感）**

- $J_{11} = 1-(v^{\ast})^2$: 平衡点における $v$ の「局所反応」$\partial f/\partial v$。$|v^{\ast}|<1$ なら正（自己増強）、$|v^{\ast}|>1$ なら負（飽和）。
- $J_{12} = -1$: 抑制変数 $w$ が $v$ を常に押し下げる。
- $J_{21} = 1/\tau$: 遅い $w$ が $v$ を追従する結合；$\tau \gg 1$ なので小さく、**$w$ は $v$ より遅い**（時間分離）。
- $J_{22} = -b/\tau$: $w$ の減衰（常に負）。

**固有値と安定性**

固有値 $\lambda$ は特性方程式 $\lambda^2 - (\mathrm{tr}\thinspace J)\lambda + \det J = 0$ の解。2 次元の Routh–Hurwitz 型判別:

$$
\mathrm{tr}\thinspace J = J_{11}+J_{22} = 1 - (v^{\ast})^2 - \frac{b}{\tau},\qquad
\det J = J_{11}J_{22}-J_{12}J_{21} = \frac{1}{\tau}\bigl(1 - b(1 - (v^{\ast})^2)\bigr).
$$

| 条件 | 線形化のタイプ |
|------|----------------|
| $\det J \lt 0$ | **鞍点**（saddle）：1 方向は不安定、もう 1 方向は安定 |
| $\det J \gt 0$ かつ $\mathrm{tr}\thinspace J \lt 0$ | **安定**（焦点またはノード） |
| $\det J \gt 0$ かつ $\mathrm{tr}\thinspace J \gt 0$ | **不安定**（焦点またはノード） |

判別式 $\Delta = (\mathrm{tr}\thinspace J)^2 - 4\det J$ で焦点かノードかを分ける。

- $\Delta < 0$: 固有値は共役複素数 → **焦点**（位相平面で渦状）。$\mathrm{tr}\thinspace J<0$ なら減衰振動で平衡点へ、$\mathrm{tr}\thinspace J>0$ なら振幅増大（Hopf 直後はここ）。
- $\Delta > 0$: 固有値は実数 → **ノード**（単調または指数の直線的接近・発散）。

本デモの 2 点（$I=0$, $I=0.5$）ではいずれも $\det J>0$、$\Delta<0$ なので **焦点型**（表の「安定焦点」「不安定焦点」）。

### Hopf 分岐

$\det J > 0$ のままパラメータを動かして $\mathrm{tr}\thinspace J$ が 0 を横切ると、共役複素固有値 $\lambda = \frac12\mathrm{tr}\thinspace J \pm i\omega$ の **実部の符号が負から正へ変わり**、安定焦点が不安定焦点に切り替わる。これが **Hopf 分岐**（Andronov–Hopf 分岐）で、平衡点の近傍に周期軌道（角振動数 $\approx\omega=\sqrt{\det J}$）が生まれる・消える点である。条件 $\mathrm{tr}\thinspace J = 0$ は

$$
(v^{\ast})^2 = 1 - \frac{b}{\tau}
$$

（$a=0.7$, $b=0.8$, $\tau=10$ のとき $(v^{\ast})^2 = 0.92$）。実際に追跡する平衡点枝（本デモでは $v^{\ast} < 0$）では、$I$ を増やすと $\mathrm{tr}\thinspace J$ が負から正へ渡り、**Hopf 分岐は $I_H \approx 0.341$**（$v^{\ast} \approx -0.959$、$\omega \approx 0.306$、周期 $2\pi/\omega \approx 20.5$）。

#### 超臨界 Hopf と亜臨界 Hopf

線形化（$\mathrm{tr}\thinspace J$ の符号）は平衡点が安定か不安定かしか教えない。分岐点の近くで **どんな周期軌道が、どちら側に生まれるか** は非線形項（2 次・3 次）で決まり、次の 2 種類に分かれる。

| | **超臨界**（supercritical） | **亜臨界**（subcritical） |
|---|---|---|
| 生まれる周期軌道 | 平衡点が不安定化した側（$\mathrm{tr}\thinspace J\gt 0$）に **安定な** リミットサイクル | 平衡点がまだ安定な側（$\mathrm{tr}\thinspace J\lt 0$）に **不安定な** 周期軌道 |
| 振幅 | 分岐点から $\sqrt{\lvert I-I_H\rvert}$ に比例して **連続的に** 0 から成長 | 分岐点を越えた瞬間、遠くの大振幅アトラクターへ **不連続に飛ぶ** |
| 双安定性 | なし | 分岐点手前で **安定平衡点と大振幅振動が共存**（不安定周期軌道が境界） |
| ヒステリシス | なし | あり（$I$ を戻しても、振動は $I_H$ より下まで続く） |
| 振動の始まり方 | 「柔らかい」発振（soft onset） | 「硬い」発振（hard onset） |

どちらになるかは **第 1 Lyapunov 係数** $\ell_1$（標準形 $\dot r = \mu r + \ell_1 r^3$ の 3 次係数）の符号で判定する: $\ell_1<0$ なら超臨界、$\ell_1>0$ なら亜臨界（Kuznetsov, *Elements of Applied Bifurcation Theory* の多重線形形式による公式で計算できる）。

**本モデル（既定パラメータ）は亜臨界**: 上記公式で $I=I_H$ において $\ell_1 \approx +0.85 > 0$。数値的にも、

- $I_{sn} \approx 0.3323 < I < I_H \approx 0.3411$ では、平衡点近くから始めた軌道は減衰する一方、$v$ を大きく蹴った軌道は振幅 $\approx 3.6$ の大振幅振動に落ち着く（**双安定**）。両者の境界が Hopf 点から生まれた不安定周期軌道で、$I_{sn}$ で緩和振動と合流して消える（周期軌道のサドルノード分岐）。
- $I$ が $I_H$ を越えると、小振幅の振動を経ずに直ちに振幅 $\approx 3.7$ の **緩和振動**へ移る。$I$ を下げ戻すと、振動は $I_{sn}$ まで続く（ヒステリシス）。

双安定の幅は $\Delta I \approx 0.0087$ と狭い。本デモの $I=0$（興奮性）と $I=0.5$（振動）はこの窓から十分離れており、`fitz_hugh_nagumo.py` の図に双安定性は現れない。窓の中の周期軌道の様子は次節「カナード現象」と図 `results/fitz_hugh_nagumo_canard.png`（(c)(d)）を参照。

（$\ell_1$ は文書作成時に別途計算した値。$I_H$, $I_{sn}$ と周期軌道は [`fitz_hugh_nagumo_canard.py`](fitz_hugh_nagumo_canard.py) で再計算できる。）

### 既定パラメータでの 2 レジーム（$a=0.7$, $b=0.8$, $\tau=10$）

| $I$ | $(v^{\ast}, w^{\ast})$（概算） | $\mathrm{tr}\thinspace J$ | $\det J$ | 線形安定性 | 非線形挙動（図） |
|-----|----------------------|------------------|----------|------------|------------------|
| $0$ | $(-1.20,\thinspace-0.62)$ | $\lt 0$ | $\gt 0$ | **安定焦点**（減衰振動） | 小摂動は平衡点へ戻るが、$v$ の大きな摂動で **1 回のスパイク**（興奮性） |
| $0.5$ | $(-0.80,\thinspace-0.13)$ | $\gt 0$ | $\gt 0$ | **不安定焦点** | 平衡点から離れ **リミットサイクル**（limit cycle、持続振動） |

$I=0$ では線形理論上は安定だが、$v$–$w$ 平面では閾値を超える摂動だけが大振幅の発火軌道になる（上表の「興奮性」）。$I=0.5$ では線形不安定焦点のまわりに安定なリミットサイクル（limit cycle）が現れる（用語: `GLOSSARY.md`）。

本スクリプトは **固有値の数値計算や分岐図のプロットは行わない**が、上記を $(v^{\ast}, w^{\ast})$ に代入すれば評価できる。

![位相平面・ヌルクラインと時系列（興奮型 $I=0$ / 振動型 $I=0.5$）](figures/fitz_hugh_nagumo.png)

### カナード現象（数値確認）

**カナード**（canard、仏語で「鴨」）は slow–fast 系に特有の軌道で、遅い多様体（ここでは $v$-ヌルクライン $w = v - v^3/3 + I$）の **反発的な枝**に長く沿って進むものをいう。FHN の $v$-ヌルクラインは N 字型で、

- 左枝（$v<-1$）・右枝（$v>1$）は **引き寄せる枝**: 軌道はここに沿ってゆっくり進む（$w$ の時間スケール $\tau$）。
- 中央枝（$-1<v<1$）は **反発する枝**: 通常の軌道は近づくとすぐ左右へはじき出される。

パラメータや初期値を指数関数的に細かく調整したときだけ、軌道は中央枝に沿って $O(1)$ の距離を進める。周期軌道の形が鴨に見えることから、van der Pol 方程式を超準解析で調べた Benoît, Callot, Diener & Diener (1981) が名付けた。幾何学的特異摂動論による標準的な扱いは Krupa & Szmolyan (2001) で、$\varepsilon = 1/\tau \to 0$ の極限では、Hopf 点から生まれた $O(\sqrt{\varepsilon})$ の小振幅周期軌道が、**指数関数的に狭い**パラメータ幅 $\sim e^{-c/\varepsilon}$ の中で中央枝に沿うカナード周期軌道を経て $O(1)$ の緩和振動へつながる（**カナード爆発**、canard explosion）。Hopf が超臨界でも亜臨界でも起こる。

[`fitz_hugh_nagumo_canard.py`](fitz_hugh_nagumo_canard.py) で既定パラメータ（$\tau=10$, $\varepsilon=0.1$）と $\tau=100$ を比べた結果:

**(1) 周期軌道の族（図 (c)(d)）**: 不安定周期軌道を Poincaré 写像の不動点として $I_{sn}<I<I_H$ で追跡した。

| $I_H$ からの位置（窓 $I_H - I_{sn}$ に対する割合） | 振幅（$v$ の peak-to-peak） |
|---|---|
| 2% | 0.09 |
| 30% | 0.37 |
| 60% | 0.58 |
| 90% | 0.89 |
| 99% | 1.22 |
| 99.9% | 1.49 |
| $I_{sn}$（緩和振動と合流） | $\approx 3.5$ |

Hopf 点近傍では振幅 $\approx 6.8\sqrt{I_H - I}$ と標準形どおりに育ち、$I_{sn}$ の直前（窓の最後の 1% 未満）で急増して緩和振動と合流する。図 (c) のとおり、大きい周期軌道ほど左枝に沿ったあと中央枝を少し登ってから折り返す（頭のない鴨）。ただし $\tau=10$ では中央枝からの $w$ 方向のずれが最大 0.3–0.6 あり、カナードとしては **ぼやけている**。$\tau=100$ にすると双安定の窓は $\Delta I \approx 0.0009$（約 1/10）に縮み、窓の 99.9% 地点でも振幅は 0.44 にとどまる（中央枝からのずれは 0.06 以下）。つまり $O(1)$ への急増は窓の端の $10^{-6}$ 程度の幅に押し込められ、$\varepsilon\to0$ の理論が予言する指数関数的に急なカナード爆発に近づく。

**(2) 興奮性の閾値（図 (a)(b)、$I=0$）**: 平衡点から $v$ を $d$ だけずらして放したときの $\max v(t)$ を調べると、

| | $d = d_c - 10^{-4}$ | $d = d_c + 10^{-4}$ | $d = d_c \pm 10^{-12}$ |
|---|---|---|---|
| $\tau=10$（$d_c \approx 0.583$） | $-0.03$ | $+1.31$ | $\approx 0.50$（中間的な応答） |
| $\tau=100$（$d_c \approx 0.438$） | $-0.68$ | $+1.93$ | $-0.46$ / $+1.87$（倍精度でも跳ぶ） |

$\tau=10$ では応答は $d$ の **連続関数**で、$d_c$ のごく近くでは中間的な大きさの応答が得られる。図 (a) のとおり、そのとき軌道は中央枝に沿って進み、途中で左（不発）か右（発火）へ離れる。つまり「閾値」は鋭い 1 点ではなく、中央枝に沿う **カナード軌道**がスパイクと不発を分けている。FitzHugh (1955) はこれを真の閾値と区別して **準閾値現象**（quasi-threshold phenomenon）と呼んだ。$\tau$ を大きくすると中間的な応答が得られる $d$ の幅は指数関数的に狭まり、$\tau=100$ では倍精度の分解能（$10^{-12}$）でも見えない、実質的な all-or-none になる。

**参考文献（カナード）**

- FitzHugh, R. (1955). Mathematical models of threshold phenomena in the nerve membrane. *Bulletin of Mathematical Biophysics*, 17, 257–278. <https://doi.org/10.1007/BF02477753>（準閾値現象の定義）
- Krupa, M., & Szmolyan, P. (2001). Relaxation oscillation and canard explosion. *Journal of Differential Equations*, 174(2), 312–368. <https://doi.org/10.1006/jdeq.2000.3929>（カナード爆発の幾何学的特異摂動論）
- Kuehn, C. (2015). *Multiple Time Scale Dynamics*. Springer. <https://doi.org/10.1007/978-3-319-12316-5>（教科書）

![カナード現象: (a) 閾値付近の軌道 (b) 応答 vs 摂動 (c) 不安定周期軌道の族 (d) 振幅 vs I](figures/fitz_hugh_nagumo_canard.png)

## 出力

| ファイル | 生成元 | 内容 |
|----------|--------|------|
| `results/fitz_hugh_nagumo.png` | `fitz_hugh_nagumo.py` | 2×2 図。上段が興奮型 $I=0$（閾値以下 $\delta v=0.12$ と閾値以上 $\delta v=0.8$）、下段が振動型 $I=0.5$。左列は $v(t)$（実線）と $w(t)$（点線）、右列はヌルクライン付きの $(v,w)$ 位相平面 |
| `results/fitz_hugh_nagumo_canard.png` | `fitz_hugh_nagumo_canard.py` | 2×2 図。(a) 閾値付近の軌道、(b) 応答の最大値 vs 摂動量（$\tau=10$, $100$）、(c) $I_{sn}\lt I\lt I_H$ の不安定周期軌道の族、(d) 周期軌道の振幅 vs $I$ |

## 実行

```bash
cd python/0_ode/fitz_hugh_nagumo
python3 fitz_hugh_nagumo.py          # 約 1 秒
python3 fitz_hugh_nagumo_canard.py   # 約 30 秒（周期軌道の shooting と閾値の二分法）
```

短縮用の環境変数はない。`fitz_hugh_nagumo.py` は `run_tests.sh`、`fitz_hugh_nagumo_canard.py` は `regenerate_figures.sh` の補助枠で実行される。
