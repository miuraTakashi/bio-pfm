# Amari 二層神経場 1D（側抑制型カーネルによる進行パルス, Fig. 10）

> **原モデル**: Amari (1977)。このページはその再実装と解説です（文献は出典の節を参照）。

![amari_neural_field の代表的な出力](figures/amari_neural_field_pulse_nucleation_check.png)

**同梱ファイル**

| ファイル | 内容 |
|----------|------|
| [`amari_neural_field.py`](amari_neural_field.py) | Fig. 10 の進行波プロファイル再現と PDE 波速検証 |
| `results/amari_neural_field_fig10.png` | 進行波の理論プロファイル図（$u_1$, $u_2$） |
| `results/amari_neural_field_pde_check.png` | PDE 時間発展から推定した波速の検証図 |
| `results/amari_neural_field_pulse_nucleation_check.png` | 静止解への局所摂動からパルス生成・移動を確認する図 |

## モデルの導出（現象論）

- **現象**: 大脳皮質のような神経組織で、興奮活動の局在したパルスが一定速度で伝わる。
- **仮説**: 神経細胞集団の平均膜電位を連続場 $u_i(x,t)$ とみなし、各点は時定数 $\tau$ で静止レベルへ緩和する。発火率は閾値型 $f(u)=1\thickspace(u\gt 0),\thinspace0\thickspace(u\le 0)$。
- **構成**: 興奮層 $u_1$ は距離に依存する非局所結合（興奮性カーネル $w_1$ と、抑制層からの抑制性カーネル $w_2$）を受ける。抑制層 $u_2$ は同じ位置の興奮層出力 $w_3 f(u_1)$ で局所的に駆動される。$h_1,h_2$ は一様な静止入力。
- 抑制層の遅れた立ち上がりがパルス後方を抑えるため、興奮域が一方向に移動する進行波が生じる（次節の式）。

## 支配方程式

$$
\tau \partial_t u_1
= -u_1
+ \int w_1(x-x') f[u_1(x')]\thinspace dx'
- \int w_2(x-x') f[u_2(x')]\thinspace dx'
+ h_1
$$

$$
\tau \partial_t u_2
= -u_2 + w_3 f[u_1(x)] + h_2
$$

カーネルはガウス形（$\int w_i\thinspace dx=A_i$）:

$$
w_i(x)=\frac{A_i}{\sqrt{2\pi}\sigma_i}
\exp\negthinspace\left(-\frac{x^2}{2\sigma_i^2}\right)
$$

- **進行波**: 共動座標 $y=x-vt$ で $u_i(x,t)=g_i(y)$ とし、興奮域を $0\lt y\lt a$ とする。論文 §8.2 の条件 $g_1(0)=g_1(a)=0$ が $(a,v)$ を決める。
- **PDE 検証の境界**: 有限区間 $[0,L]$ で、畳み込みは区間外を $f=0$ とするゼロ埋め（`np.convolve(..., mode="same")`）。周期境界ではない。
- **初期条件**: 波速検証は理論プロファイル $g_i(x-y_0)$、パルス生成検証は静止解 $(u_1,u_2)=(h_1,h_2)$ に $u_1$ のガウス摂動を加えたもの。

## 出典（原著・標準文献）

- Amari, S. (1977). Dynamics of pattern formation in lateral-inhibition type neural fields. *Biological Cybernetics*, 27(2), 77–87. <https://doi.org/10.1007/BF00337259>
- 原著 PDF（手元）: `References/amari_neural_field/Amari_1977_BiolCybernetics_neural_field.pdf`（git 管理外）

### 公開実装との類似（コード出典の注記）

本スクリプトは Amari (1977) の式に基づくアトラス用実装であり、下記リポジトリのソースを転載したものではない。メキシカンハットカーネル＋畳み込みという構成は公開の neural field デモと近い。

- Wojtak, W. *neural-fields-python*: <https://github.com/w-wojtak/neural-fields-python>

## 数値計算スキーム

1. **進行波解（半解析）**: $g_2$ は §8.2 の区分的陽な式、$g_1(y)=\frac{1}{v\tau}\int_y^\infty e^{(y-y')/(v\tau)}K(y')\thinspace dy'+h_1$（$K$ は興奮域・抑制域上のカーネル積分）を台形則で評価する。条件 $g_1(0)=g_1(a)=0$ を `scipy.optimize.root`（`hybr`）で解いて $(a,v)$ を求め、Fig. 10 相当のプロファイルを描く。
2. **PDE 波速検証**: 理論プロファイルを初期値として、陽的オイラー（$\Delta t=0.002$、$\Delta x=0.05$）で積分する。畳み込みは半幅 60 の離散カーネルとの `np.convolve`（ゼロ埋め）。$f(u_1)\gt 0.5$ となる右端位置を時刻に対して線形フィットし、速度を理論値 $v$ と比較する。
3. **パルス生成検証**: 静止解 + 局所ガウス摂動から同じ陽的オイラーで積分し、活動域が生じて移動するか、右端速度が $v$ に近いかを確認する。

## パラメータ一覧

`AmariParams` の既定値（論文 p. 86 の数値例）と `main()` の検証設定。

| 識別子 | 記号 | 既定値 | 単位 | 意味 |
|--------|------|--------|------|------|
| `A1` | $A_1$ | 2.0 | — | 興奮性カーネルの総重み |
| `A2` | $A_2$ | 4.0 | — | 抑制性カーネルの総重み |
| `sigma1` | $\sigma_1$ | 1.0 | — | 興奮性カーネル幅 |
| `sigma2` | $\sigma_2$ | 1.5 | — | 抑制性カーネル幅 |
| `w3` | $w_3$ | 2.0 | — | 興奮層→抑制層の局所結合 |
| `h1` | $h_1$ | -0.1 | — | 興奮層の静止入力 |
| `h2` | $h_2$ | -1.0 | — | 抑制層の静止入力 |
| `tau` | $\tau$ | 1.0 | — | 時定数 |
| `a0`, `v0` | — | 7.6, 7.3 | — | 求根の初期推定値（論文記載の $a\approx 7.6$, $v\approx 7.3$） |
| `dx` | $\Delta x$ | 0.05 | — | PDE 検証の格子間隔 |
| `dt` | $\Delta t$ | 0.002 | — | PDE 検証の時間刻み（陽的オイラー） |
| `L`, `t_end`, `y0` | — | 140, 6.0, 20 | — | 波速検証の区間長・終了時刻・初期波位置（`main()` の値。関数既定は `L=120`, `t_end=8`, `y0=15`） |
| `L`, `t_end`, `x0`, `sigma0`, `amp_u1` | — | 140, 8.0, 70, 1.0, 2.2 | — | パルス生成検証の区間長・終了時刻・摂動中心・幅・振幅（`main()` の値。関数既定は `x0=20`, `sigma0=1.2`, `amp_u1=2.0`） |

## 出力

- `results/amari_neural_field_fig10.png`: Fig. 10 相当の $u_1, u_2$ プロファイル（興奮域・抑制域を網掛け）
- `results/amari_neural_field_pde_check.png`: PDE スナップショットと波前速度フィット
- `results/amari_neural_field_pulse_nucleation_check.png`: 静止解 + 局所摂動からのパルス生成・移動の確認

実行時に標準出力へ、推定された波の幅 `a`・波速 `v`、抑制層の興奮区間、PDE からのフィット速度、摂動初期値テストでのパルス生成有無と右エッジ速度が表示される。

## 実行

```bash
cd python/1_continuous_scheme/1_4_nonlocal_term/amari_neural_field
python3 amari_neural_field.py
```


## 2D pattern stock
- x-t plotを100%
