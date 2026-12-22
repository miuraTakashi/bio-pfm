# Lorenz 方程式（3 変量 ODE・カオス・アトラクター）

対応スクリプト: [`lorentz_attractor.py`](lorentz_attractor.py)。補足ノート: [`lorentz_attractor_noise_vs_chaos_notes.md`](lorentz_attractor_noise_vs_chaos_notes.md)（時系列だけからノイズかカオスかを見分ける手順）。

**綴りについて**: 方程式の名前は **Lorenz**（Edward N. Lorenz）が正しい。フォルダ名・ファイル名の `lorentz_attractor` は移植元 Mathematica ノート（`ChaosLorentzAttractor.nb`）以来の歴史的な綴りで、ギャラリー・PPT 生成・Mathematica 側・移植元表などから参照されているため、そのままにしている。

## モデルの導出（現象論）

現象論的導出は省略。Rayleigh–Bénard対流の極限理想化として Lorenz (1963) が導入した **3 変量 ODE** を、カオス・ストレンジアトラクタの標準例として採用（出典参照）。

## 支配方程式

$$
\dot{x} = \sigma(y-x),\quad
\dot{y} = \rho x - y - xz,\quad
\dot{z} = xy - \beta z.
$$

## 出典（原著・標準文献）

- Lorenz, E. N. (1963). Deterministic nonperiodic flow. *Journal of the Atmospheric Sciences*, 20(2), 130–141. <https://doi.org/10.1175/1520-0469(1963)020%3C0130:DNF%3E2.0.CO;2>
- 教科書的総説: Sparrow, C. (1982). *The Lorenz Equations: Bifurcations, Chaos, and Strange Attractors* (Applied Mathematical Sciences, Vol. 41). Springer. <https://doi.org/10.1007/978-1-4612-5767-7>
- **Mathematica（移植元）**: [`ChaosLorentzAttractor.nb`](../../../Mathematica/0_ode/lorentz_attractor/ChaosLorentzAttractor.nb)

### 公開実装との類似（コード出典の注記）

本スクリプトは上記 Mathematica ノートのオイラー積分（`oneStep` + `NestList` 相当）の移植であり、下記サイトのソースを転載したものではない。$\sigma=10$, $\beta=8/3$ と陽的オイラーは教育用デモで標準だが、本実装の既定は $\rho=56$（`28.0 * 2`、Mathematica ノートの値を踏襲）で、古典デモの $\rho=28$ とは異なる。

- Matplotlib ギャラリー *Lorenz Attractor*（$\sigma=10$, $\rho=28$, $\beta\approx 8/3$, 陽的オイラー）: <https://matplotlib.org/stable/gallery/mplot3d/lorenz_attractor.html>

## カオス（chaos）の要点

**カオス**（chaos）とは、決定論的な常微分方程式から生じるのに、長期的な振る舞いが **周期関数のように繰り返さない**（非周期）現象の総称である。Lorenz (1963) は大気対流の簡略モデルから、こうした **決定論的かつ非周期的な流れ**（deterministic nonperiodic flow）を報告した。

本モデルで押さえるべき性質は次の 3 点。

1. **初期値鋭敏性**（sensitive dependence on initial conditions）  
   初期条件をごくわずか変えると、しばらくは近い軌道でも、2 軌道の差 $|\delta(t)|$ は最大リヤプノフ指数 $\lambda_{\max}$ を使って $|\delta(t)|\approx|\delta_0|\,e^{\lambda_{\max}t}$ と指数関数的に広がり、長時間後の位置予測は実質不可能になる。これが「蝶の羽ばたき」比喩の数学的な中身である。本スクリプトは $10^{-8}$ だけずらした 2 軌道でこれを示す（下の 2 枚目の図）。

2. **有界だが非周期**  
   軌道は $(x,y,z)$ 空間の有限領域にとどまるが、同じ状態に正確には二度と戻らない。**ストレンジ・アトラクター**（strange attractor）と呼ばれる fractal 様の吸引集合の上を永遠に巡る。

3. **パラメータ依存**  
   $\rho$ が小さいと平衡点付近に落ち着く（非カオス）。$\rho$ を大きくすると平衡点が不安定化し、上記の吸引子が現れる。文献で最も有名なのは $\sigma=10$, $\beta=8/3$, $\rho=28$ の **バタフライ型**吸引子。本スクリプトは $\rho=56$（`28.0 * 2`）なので、形状・リング構造は古典図と一致しない場合があるが、**有界な非周期軌道**というカオス的性質は同様に観察できる。

**決定論との関係**: 方程式は完全に決定的だが、初期誤差・丸め誤差が増幅されるため、数値実験も「短期は予測可能、長期は予測不能」というカオスの見え方になる。本コードは最大リヤプノフ指数を計算するが、分岐図は計算しない（下記 **数理解析**）。

![時系列 $x(t)$ と 3 次元位相空間の軌道](results/lorentz_attractor.png)

![初期値鋭敏性: 10^-8 だけずらした 2 軌道の x(t) と差 |δ(t)| の片対数プロット](results/lorentz_attractor_divergence.png)

### 時系列データだけがあるとき：ノイズかカオスか

不規則で非周期な時系列は、決定論的カオスでも確率的ノイズでも生じるので、1 本の波形の見た目だけでは区別できない。見分けるには、(1) 測定ノイズの切り分け、(2) 遅延埋め込みによる位相空間の再構成、(3) 短期予測の誤差の伸び方（$\lambda_{\max}$）を積み上げ、自己相関やスペクトルは補助に使う。手順と判断の目安は補足ノート [`lorentz_attractor_noise_vs_chaos_notes.md`](lorentz_attractor_noise_vs_chaos_notes.md) にまとめた。

## 数値計算スキーム

- **時間**: 陽的オイラー（`one_step`）。
- **最大リヤプノフ指数**: Benettin 法（`max_lyapunov`）。吸引子上の点（$t=50$ の状態）と、そこから $x$ を $\delta_0=10^{-8}$ ずらした点を同じオイラー法で進め、10 ステップごとに差の長さを $\delta_0$ へ戻して対数伸長率 $\ln(|\delta|/\delta_0)$ を積算し、50000 ステップ（$t=500$）で平均する。

**精度の注意**: $\rho=56$ では吸引子が大きく（$|x|\lesssim 30$, $z\lesssim 95$）、ベクトル場の速さ $|\dot{\mathbf{x}}|$ は最大 $10^3$ 程度に達するため、$\Delta t=0.01$ の陽的オイラーは 1 ステップで状態が $O(10)$ 動く粗い積分になる。RK4（$\Delta t=0.001$）を基準に比較すると（$t\le 500$、初期 10% を除く）:

| 積分法 | $\max\lvert x\rvert$ | $\max z$ | $\langle z\rangle$ |
|--------|-----------|----------|--------------------|
| Euler, $\Delta t=0.01$（本スクリプト） | 33.6 | 113.2 | 53.3 |
| Euler, $\Delta t=0.001$ | 29.4 | 94.8 | 51.2 |
| RK4, $\Delta t=0.001$（基準） | 29.1 | 93.6 | 51.0 |

本スクリプトの図は **吸引子を 15–20% ほど大きく描いている**（$\rho=28$ でも $\max z$ が約 14% 過大）。カオスの定性的性質（有界・非周期・二葉構造）の観察には足りるが、吸引子の寸法や統計量を議論するなら $\Delta t$ を 1/10 にするか RK4 / `scipy.integrate.solve_ivp` を使う。なお個々の軌道はカオスのため積分法ごとに短時間で食い違うが、これは初期値鋭敏性によるもので、比較すべきは上表のような吸引子上の統計量である。

## パラメータ一覧

| 識別子 | 記号 | 既定値 | 単位 | 意味 |
|--------|------|--------|------|------|
| `sigma` | $\sigma$ | 10.0 | — | Lorenz パラメータ |
| `rho` | $\rho$ | 56.0 | — | コードでは `28.0 * 2`（古典値 28 より大きい）。移植元 Mathematica ノートの値 `ρ = 28.*2` をそのまま採用しており、ノートに選定理由の記載はない |
| `beta` | $\beta$ | 8/3 | — | Lorenz パラメータ |
| `dt` | $\Delta t$ | 0.01 | — | 時間刻み |
| `n_steps` | — | 100000 | — | ステップ数 |
| `xyz0` | — | (0.1, 0, 0) | — | 初期条件 |

## 数理解析

- **平衡点**: $\dot x=\dot y=\dot z=0$ から、原点以外に $\rho>1$ で $C^\pm= (\pm\sqrt{\beta(\rho-1)},\,\pm\sqrt{\beta(\rho-1)},\,\rho-1)$ が現れる（$\rho=1$ で原点からのピッチフォーク分岐）。$C^\pm$ は
  $$
  \rho_H = \frac{\sigma(\sigma+\beta+3)}{\sigma-\beta-1} \approx 24.74 \quad (\sigma=10,\ \beta=8/3)
  $$
  で **亜臨界 Hopf 分岐**により不安定化し、$\rho>\rho_H$ では安定な平衡点がなくなってカオス吸引子が唯一の吸引集合になる（$24.06 \lesssim \rho < \rho_H$ ではカオス吸引子と安定な $C^\pm$ が共存）。古典値 $\rho=28$ も本実装の $\rho=56$ も $\rho_H$ より上にある（詳細は Sparrow 参照）。
- **古典パラメータ**: $\sigma=10$, $\beta=8/3$, $\rho=28$ のバタフライ吸引子が最も引用される。本実装は $\rho=56$ のため、吸引子の細部は異なる。
- **最大リヤプノフ指数**: 本スクリプトの値（Euler, $\Delta t=0.01$, $\rho=56$）は $\lambda_{\max}\approx 1.65$。同じ Benettin 法で積分法を変えると次のとおりで、刻みの粗さが $\lambda_{\max}$ も 2 割ほど大きく見せている（吸引子の寸法の過大評価と同じ傾向。**数値計算スキーム** 節）。古典値 $\rho=28$ の RK4 の値は文献値 $\approx 0.906$ と一致する。

  | 積分法 | $\rho=28$ | $\rho=56$ |
  |--------|-----------|-----------|
  | Euler, $\Delta t=0.01$（本スクリプト） | 1.04 | 1.64 |
  | Euler, $\Delta t=0.001$ | 0.91 | 1.42 |
  | RK4, $\Delta t=0.002$（基準） | 0.90 | 1.37 |

- 2 軌道の差の図では、$|\delta(t)|$ は傾き $\lambda_{\max}$ の直線のまわりで揺らぎながら増え（局所的な伸長率は吸引子上の場所で異なる）、$t\approx 12$ で吸引子の大きさ程度に達して頭打ちになる。
- 本スクリプトは **平衡点の線形安定性・分岐図は計算しない**。

## 出力

- `results/lorentz_attractor.png` — 1×2 図。左は時系列 $x(t)$（$0\le t\le 1000$）、右は $(x,y,z)$ の 3 次元軌道。
- `results/lorentz_attractor_divergence.png` — 1×2 図。(a) 吸引子上の点とそこから $x$ を $10^{-8}$ ずらした点から出発した 2 軌道の $x(t)$、(b) 差 $|\delta(t)|$ の片対数プロットと $\delta_0 e^{\lambda_{\max}t}$ の比較。

どちらも「カオス（chaos）の要点」節に埋め込んでいる。

## 実行

```bash
cd python/0_ode/lorentz_attractor
python3 lorentz_attractor.py   # 約 2 秒
```

短縮用の環境変数はない。[`run_tests.sh`](../../scripts/run_tests.sh) で実行される。
