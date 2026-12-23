# Ornstein–Uhlenbeck（OU）過程（1 変量 SDE・平均回帰する確率過程）

> **原モデル**: Uhlenbeck & Ornstein (1930)。このページはその再実装と解説です（文献は出典の節を参照）。

対応スクリプト: [`ornstein_uhlenbeck_process.py`](ornstein_uhlenbeck_process.py)。パラメータ表はソースの既定値に準拠（変更時はコードと併せて更新してください）。

## モデルの導出（現象論）

Brown 粒子の速度（または位置）$X_t$ が **ランダムな衝突力＋復元力**（平均回帰）に従うと仮定する。

- **仮説**: 周囲の分子との衝突による力を、時間相関のない白色ノイズ $\sigma\thinspace\xi(t)$（$\xi\thinspace dt = dW_t$）で近似する。これに加え、平衡値 $\mu$ からのずれに比例して引き戻す力 $-\theta(X_t-\mu)$（速度なら粘性抵抗、位置なら調和ポテンシャル $U=\frac{\theta}{2}(x-\mu)^2$ の勾配）が働く。
- **構成関係**: Langevin 方程式 $\dot X_t = -\theta(X_t-\mu) + \sigma\thinspace\xi(t)$ を Itô 形で書くと、次節の SDE になる。
- **確率密度**: 同じ SDE から、密度 $p(x,t)$ の Fokker–Planck 方程式 $\partial_t p = \partial_x[\theta(x-\mu)p] + \frac{\sigma^2}{2}\partial_x^2 p$ が導かれる（ドリフト＋拡散係数 $D=\sigma^2/2$）。
- 次節はその連続時間 SDE、数値計算スキーム節で厳密な離散時間更新を与える。

## 支配方程式

**確率微分方程式**（SDE）:

$$
dX_t = \theta(\mu - X_t)\thinspace dt + \sigma\thinspace dW_t,
\qquad X_0 = x_0,
$$

ここで $\theta > 0$ は **平均回帰速度**、$\mu$ は **長期平均**、$\sigma > 0$ は **ノイズ強度**（拡散係数は $D=\sigma^2/2$）、$W_t$ は標準 **ウィーナー過程**（Brown 運動）である。ドリフト項 $\theta(\mu - X_t)$ により $X_t$ は $\mu$ 方向へ引き戻される（**平均回帰**、mean reversion）。拡散項 $\sigma\thinspace dW_t$ がランダムな揺らぎを与える。

**等価形**（定常 OU）:

$$
dX_t = -\theta X_t\thinspace dt + \sigma\thinspace dW_t \quad (\mu = 0),
$$

または $Y_t = X_t - \mu$ とおけば $dY_t = -\theta Y_t\thinspace dt + \sigma\thinspace dW_t$ となり、$\mu$ は平行移動に相当する。

## 出典（原著・標準文献）

- Uhlenbeck, G. E., & Ornstein, L. S. (1930). On the Theory of the Brownian Motion. *Physical Review*, 36(5), 823–841. <https://doi.org/10.1103/PhysRev.36.823>
- Gardiner, C. (2009). *Stochastic Methods: A Handbook for the Natural and Social Sciences* (4th ed., Springer Series in Synergetics). Springer. <https://doi.org/10.1007/978-3-540-70713-4>（OU 過程・Fokker–Planck 方程式の標準的記述）
- Øksendal, B. (2003). *Stochastic Differential Equations: An Introduction with Applications* (6th ed.). Springer. <https://doi.org/10.1007/978-3-642-14394-6>（Itô 積分・線形 SDE の解法）
- 金融・時系列文脈: Vasicek, O. (1977). An equilibrium characterization of the term structure. *Journal of Financial Economics*, 5(2), 177–188. <https://doi.org/10.1016/0304-405X(77)90016-2>（金利モデルとしての OU / Vasicek モデル）

## 数値計算スキーム

本スクリプトは **Euler–Maruyama 法は用いない**。OU 過程は有限時間 $\Delta t$ ごとの **条件付き正規分布**（ガウス遷移）が厳密に書けるため、`ou_transition_step` で **exact 更新**を行う:

$$
X_{t+\Delta t}\thinspace\big|\thinspace X_t \sim \mathcal{N}\negthinspace\left(
\mu + (X_t - \mu)\thinspace e^{-\theta\Delta t},\thickspace
\frac{\sigma^2}{2\theta}\bigl(1 - e^{-2\theta\Delta t}\bigr)
\right).
$$

- **利点**: 遷移分布が厳密なので **離散化バイアスはゼロ**（$\Delta t$ の大きさによらず、格子時刻での平均・分散・自己相関が理論値と一致する）。Euler–Maruyama では $\Delta t$ に比例するバイアスが生じる（例: 定常分散が $\sigma^2/(2\theta)$ でなく $\sigma^2/(\theta(2-\theta\Delta t))$ になる）。
- **実装**: `simulate_ou` が `n_paths` 本の独立パスを生成。各図（**出力** 節の図 1–3）で経験統計量と上記の解析式を比較する。

## パラメータ一覧

| 識別子 | 記号 | 既定値 | 単位 | 意味 |
|--------|------|--------|------|------|
| `mu` | $\mu$ | 0.0 | — | 長期平均（定常分布の中心） |
| `theta` | $\theta$ | 1.0 | 1/時間 | 平均回帰速度 |
| `sigma` | $\sigma$ | 1.0 | — | ノイズ強度（$dW_t$ に対する振幅。拡散係数は $D=\sigma^2/2$） |
| `x0` | $x_0$ | 2.0 | — | 初期値（$\mu$ から離して平均回帰を可視化） |
| `t_end` | — | 10.0 | — | シミュレーション終了時刻 |
| `dt` | $\Delta t$ | 0.01 | — | 時間刻み |
| `n_paths` | — | 200 | — | 独立サンプルパスの本数 |
| `burn_in_steps` | — | 500 | — | 定常統計用に捨てる初期ステップ数（$5.0/\Delta t$） |
| `check_times` | — | 0.5, 2.0, 10.0 | — | 周辺分布を比較する時刻（**出力** 節の図 2） |
| `psd_t_end` | — | 200.0 | — | PSD 推定用シミュレーション長 |
| `psd_burn_in` | — | 2000 | — | PSD 用 burn-in ステップ数（$20.0/\Delta t$） |

## 数理解析

### 平均の時間発展

SDE 両辺の期待値をとる（$W_t$ のマルティンゲール性より $dW_t$ の期待は 0）:

$$
\frac{d}{dt}\thinspace\mathbb{E}[X_t] = \theta\bigl(\mu - \mathbb{E}[X_t]\bigr).
$$

これは $\mathbb{E}[X_t]$ についての 1 次常微分方程式。初期条件 $\mathbb{E}[X_0]=x_0$ の解は

$$
\mathbb{E}[X_t] = \mu + (x_0 - \mu)\thinspace e^{-\theta t}.
$$

- $x_0 \neq \mu$ なら指数関数的に $\mu$ へ収束（**平均回帰**）。
- 定常状態 ($t\to\infty$): $\mathbb{E}[X_t] \to \mu$。

コード: `ou_mean`。

### 分散の時間発展

**方法 1（分散の ODE）**  
$m(t)=\mathbb{E}[X_t]$、$v(t)=\mathrm{Var}(X_t)$ とする。Itô の公式より

$$
dX_t^2 = 2X_t\thinspace dX_t + (dX_t)^2
= 2X_t\bigl[\theta(\mu-X_t)\thinspace dt + \sigma\thinspace dW_t\bigr] + \sigma^2\thinspace dt.
$$

期待値をとると

$$
\frac{d}{dt}\thinspace\mathbb{E}[X_t^2] = 2\theta\mu\thinspace\mathbb{E}[X_t] - 2\theta\thinspace\mathbb{E}[X_t^2] + \sigma^2.
$$

$v(t) = \mathbb{E}[X_t^2] - m(t)^2$ と $m(t)$ の ODE を組み合わせると

$$
\frac{dv}{dt} = -2\theta\thinspace v + \sigma^2,
\qquad v(0) = 0.
$$

（初期値 $x_0$ は確定的なので $v(0)=0$。）

解は

$$
\mathrm{Var}(X_t) = \frac{\sigma^2}{2\theta}\bigl(1 - e^{-2\theta t}\bigr).
$$

**方法 2（中心化過程）**  
$Y_t = X_t - \mathbb{E}[X_t]$ とすると $dY_t = -\theta Y_t\thinspace dt + \sigma\thinspace dW_t$、$Y_0=0$。同様に $\mathrm{Var}(Y_t)=\mathrm{Var}(X_t)$ が上式を満たす。

- $t=0$ で分散 0（確定的初期値）。
- $t\to\infty$ で $\mathrm{Var}(X_t) \to \sigma^2/(2\theta)$（**定常分散**）。

コード: `ou_variance`, `ou_stationary_variance`。

### 定常分布

Fokker–Planck 方程式の定常解（または上式の $t\to\infty$）より、定常分布は

$$
\pi(x) = \mathcal{N}\negthinspace\left(\mu,\thickspace\frac{\sigma^2}{2\theta}\right)
= \frac{1}{\sqrt{2\pi\thinspace\sigma^2/(2\theta)}}
\exp\negthinspace\left(-\frac{(x-\mu)^2}{\sigma^2/\theta}\right).
$$

本デモの既定値 ($\mu=0$, $\sigma=1$, $\theta=1$) では $\mathcal{N}(0,\thinspace0.5)$。

図 1(d) では `burn_in_steps` 以降のサンプルをヒストグラム化し、上記 PDF と重ね合わせる。

### 自己相関（定常状態）

定常 OU 過程（$t\to\infty$、$X_t \sim \mathcal{N}(\mu,\thinspace\sigma^2/(2\theta))$）では、ラグ $\tau$ に対する自己相関関数は

$$
\rho(\tau) = \frac{\mathrm{Cov}(X_t, X_{t+\tau})}{\mathrm{Var}(X_t)}
= e^{-\theta|\tau|}.
$$

- $\tau=0$ で 1、$|\tau|$ が増えると指数減衰。
- **相関時間**の目安: $1/\theta$（$e^{-1}$ に減るラグ）。

図 1(c) では burn-in 後の各パスから経験的自己相関を計算し、パス平均と $e^{-\theta|\tau|}$ を比較する（`ou_autocorrelation`, `empirical_autocorrelation`）。

### パワースペクトル（定常状態）

定常 OU 過程の **自己共分散関数**（autocovariance）は

$$
R(\tau) = \mathrm{Cov}(X_t, X_{t+\tau})
= \frac{\sigma^2}{2\theta}\thinspace e^{-\theta|\tau|}.
$$

$\mu$ は定常平均であり、共分散・スペクトルには影響しない（$Y_t = X_t - \mu$ で同じ $R$ になる）。

#### Wiener–Khinchin の定理

広義定常過程では、自己共分散 $R(\tau)$ と **両側**パワースペクトル密度 $S(\omega)$（角周波数 $\omega$）が Fourier 変換で対応する:

$$
S(\omega) = \int_{-\infty}^{\infty} R(\tau)\thinspace e^{-i\omega\tau}\thinspace d\tau,
\qquad
R(\tau) = \frac{1}{2\pi}\int_{-\infty}^{\infty} S(\omega)\thinspace e^{i\omega\tau}\thinspace d\omega.
$$

$R(\tau)$ が偶関数 $e^{-\theta|\tau|}$ なので $S(\omega)$ も偶関数（実数・非負）になる。$\int_{-\infty}^{\infty} e^{-\theta|\tau|} e^{-i\omega\tau}\thinspace d\tau = 2\theta/(\theta^2+\omega^2)$ より

$$
\boxed{
S(\omega) = \frac{\sigma^2}{\theta^2 + \omega^2}
}.
$$

（Lorentz 型 / Cauchy 型。）

コード: `ou_power_spectral_density`, `ou_autocovariance`。

#### スペクトルの形状と特徴周波数

| 周波数域 | 漸近 | 意味 |
|----------|------|------|
| $\omega \ll \theta$ | $S(\omega) \approx \sigma^2/\theta^2$ | **低周波でほぼ平坦**（白ノイズほど尖らない） |
| $\omega = \theta$ | $S(\theta) = \sigma^2/(2\theta^2)$ | 半値幅（最大値 $S(0)=\sigma^2/\theta^2$ の 1/2） |
| $\omega \gg \theta$ | $S(\omega) \approx \sigma^2/\omega^2$ | **$1/\omega^2$ 減衰**（高周波成分が強く抑えられる） |

- **コーナー角周波数**（特性角周波数）: $\omega_c = \theta$。Hz 表記では $f_c = \theta/(2\pi)$。
- **物理的解釈**: OU 過程は「白ノイズ $\sigma\thinspace dW_t$」を **1 次ローパスフィルタ**（時定数 $1/\theta$）で平滑化した信号とみなせる。平均回帰速度 $\theta$ が大きいほど高周波カットオフが上がり、時系列はより「白っぽく」揺れる。

#### 片側スペクトル・Hz 表記・分散との関係

実データ解析（Welch 法など）では **片側**・**Hz** の PSD $P(f)$ を使うことが多い。$f = \omega/(2\pi)$ として

$$
P(f) = \frac{2\sigma^2}{\theta^2 + (2\pi f)^2},
\qquad
\int_0^{\infty} P(f)\thinspace df = \mathrm{Var}(X_t) = \frac{\sigma^2}{2\theta}.
$$

コード: `ou_power_spectral_density_hz`。図 3(a) は burn-in 後の時系列に Welch 法を適用し、パス平均と上式を log–log で比較する。

#### 他のノイズとの比較

| 過程 | 定常性 | 低周波 | 高周波 | スペクトル形状 |
|------|--------|--------|--------|----------------|
| **白ノイズ** | 定常 | 平坦 | 平坦 | $S(\omega) \sim \mathrm{const}$ |
| **OU 過程** | 定常 | 平坦 ($\to \sigma^2/\theta^2$) | $\sim 1/\omega^2$ | Lorentz 型 |
| **Brown 運動**（$dX = \sigma\thinspace dW$） | 非定常 | $\sim 1/\omega^2$ | $\sim 1/\omega^2$ | スペクトル定義が別（増分は白） |

OU は **有限分散の定常ガウス過程**であり、白ノイズより低周波が強く、Brown 運動のように分散が発散しない点がスペクトルにも現れる。

**用語の注意（赤ノイズ）**: 「赤ノイズ」（red noise）は低周波が強いノイズの総称で、文献により **OU 過程・AR(1)**（気候学・時系列解析での慣用）を指す場合と、**Brown 運動**（$1/\omega^2$ 型の Brownian noise）を指す場合がある。前者なら OU そのもの、後者なら上表の Brown 運動の行に当たるため、本表では独立の行を設けない。

#### 離散時間（AR(1)）との対応

刻み $\Delta t$ の exact 更新 $X_{n+1} = \mu + (X_n-\mu)e^{-\theta\Delta t} + \varepsilon_n$（$\varepsilon_n$ は i.i.d. ガウス）は **AR(1)** である。連続極限 $\Delta t \to 0$ で上記 Lorentz 型 $S(\omega)$ を回収する。サンプリング周波数 $f_s = 1/\Delta t$ では **ナイキスト周波数** $f_{\mathrm{Nyq}} = f_s/2$ より上に理論スペクトルは存在せず、$\Delta t$ が大きいと高周波側で離散化による歪みが出る（本デモは $\Delta t=0.01$, $\theta=1$ で $f_c \approx 0.16\thinspace\mathrm{Hz} \ll f_{\mathrm{Nyq}}=50\thinspace\mathrm{Hz}$ と十分離れている）。

#### 非定常初期区間

$t$ が小さい区間（$x_0$ から平均・分散が定常値へ緩和する間）は、厳密な PSD は時間依存であり、上記 $S(\omega)$ は **定常状態**（本デモでは burn-in 後）での式である。平均回帰の指数減衰 $e^{-\theta t}$ がスペクトルに現れるのは主に **低周波側のエネルギー過剰**としてであり、十分長い burn-in で除去する。

### 有限時刻の周辺分布（ガウス性）

線形 SDE である OU 過程は **任意の $t$ で $X_t$ がガウス分布**に従う:

$$
X_t \sim \mathcal{N}\negthinspace\left(
\mu + (x_0-\mu)\thinspace e^{-\theta t},\thickspace
\frac{\sigma^2}{2\theta}\bigl(1 - e^{-2\theta t}\bigr)
\right).
$$

図 2 では $t=0.5,\thinspace2,\thinspace10$ におけるヒストグラムと上記理論 PDF を比較する。$t$ が大きいほど平均は $\mu$ に、分散は $\sigma^2/(2\theta)$ に近づく。

### 遷移カーネル（1 ステップ exact 更新の根拠）

条件付き分布 $X_{t+\Delta t}\thinspace|\thinspace X_t=x$ もガウスである。時刻 $t$ から測った時間 $s\in[0,\Delta t]$ 上の SDE

$$
dZ_s = \theta(\mu - Z_s)\thinspace ds + \sigma\thinspace dW_s, \quad Z_0 = x,\thickspace s\in[0,\Delta t]
$$

の解は

$$
Z_{\Delta t} = \mu + (x-\mu)\thinspace e^{-\theta\Delta t}
+ \sigma\int_0^{\Delta t} e^{-\theta(\Delta t-s)}\thinspace dW_s.
$$

積分項は平均 0 のガウス乱数で、分散は

$$
\sigma^2\int_0^{\Delta t} e^{-2\theta(\Delta t-s)}\thinspace ds
= \frac{\sigma^2}{2\theta}\bigl(1 - e^{-2\theta\Delta t}\bigr).
$$

これが `ou_transition_step` の更新式の理論的根拠である。

### OU 過程の位置づけ（他モデルとの対比）

| 性質 | OU 過程 | 幾何ブラウン運動 $dX=\mu X\thinspace dt+\sigma X\thinspace dW$ | 決定論 ODE（本 `0_ode` の他モデル） |
|------|---------|-----------------------------------------------|--------------------------------------|
| ランダム性 | あり（$dW_t$） | あり | なし |
| 平均 | $\mu$ へ回帰 | ドリフトで発散しうる | 平衡点・周期軌道など |
| 定常分布 | ガウス（有界分散） | なし（各時刻の周辺分布は対数正規） | 軌道のみ |
| 解析 | 1 次線形 SDE で閉形式 | 線形 SDE（乗法的ノイズ）で閉形式 $X_t=X_0\exp\bigl((\mu-\sigma^2/2)t+\sigma W_t\bigr)$ | 平衡点・線形化など |

パターン形成・反応拡散系では、**外部ノイズ**や **フィルタリングされた乱数源**として OU 過程（またはその離散版）が使われることがある。本アトラスでは **確率過程単体**の統計的性質を可視化する入門デモとして同梱している。

### 本スクリプトが計算しないもの

- **共分散** $\mathrm{Cov}(X_s, X_t)$ の一般形（$s \neq t$、非定常）のプロット
- **Euler–Maruyama** との離散化誤差比較
- **パラメータ推定**（最尤・カルマン・ベイズ）
- **多次元 OU** や **相関ノイズ**
- **時間依存スペクトル**（非定常初期区間の evolutive PSD）

必要なら上記の解析式を拡張して別スクリプトに追加できる。

## 出力

1 回の実行で 3 枚の図を生成する（いずれも乱数シード固定）。本文では「図 1(c)」のように **図番号＋パネル記号** で参照する。

| 図 | ファイル | 内容 | 本文の対応箇所 |
|----|----------|------|----------------|
| 図 1 | `results/ornstein_uhlenbeck_process.png` | 2×2 図、パネル (a)–(d)（下表） | 「定常分布」「自己相関（定常状態）」「分散の時間発展」 |
| 図 2 | `results/ornstein_uhlenbeck_process_marginals.png` | 1×3 図。$t=0.5,\thinspace2,\thinspace10$ における周辺分布のヒストグラムと理論 PDF | 「有限時刻の周辺分布（ガウス性）」 |
| 図 3 | `results/ornstein_uhlenbeck_process_psd.png` | 1×2 図。(a) Welch 推定のパワースペクトルと理論 Lorentz 型（両対数）、(b) 同じ比較の線形表示 | 「パワースペクトル（定常状態）」 |

**図 1 のパネル**

| パネル | 内容 | 理論と照合する量 |
|--------|------|------------------|
| 1(a) | サンプルパス、$\mathbb{E}[X_t]$、$\pm 1$ 標準偏差帯 | `ou_mean`, `ou_std` |
| 1(b) | パス間の経験分散 vs 時間 | `ou_variance`, 定常値 $\sigma^2/(2\theta)$ |
| 1(c) | burn-in 後の自己相関 | $e^{-\theta\lvert\tau\rvert}$ |
| 1(d) | 定常区間のヒストグラム | $\mathcal{N}(\mu,\thinspace\sigma^2/(2\theta))$ |

![図 1: 統計的性質の概要（パス・分散・自己相関・定常分布）](figures/ornstein_uhlenbeck_process.png)

![図 2: 固定時刻における周辺分布（$t=0.5,\thinspace2,\thinspace10$）](figures/ornstein_uhlenbeck_process_marginals.png)

![図 3: パワースペクトル（Welch 推定 vs 理論 Lorentz 型）](figures/ornstein_uhlenbeck_process_psd.png)

## 実行

```bash
cd python/0_ode/ornstein_uhlenbeck_process
python3 ornstein_uhlenbeck_process.py   # 約 4 秒
```

短縮用の環境変数はない。`regenerate_figures.sh` の補助枠で実行される。
