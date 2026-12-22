# Swift–Hohenberg 1D（波数選択による周期パターン）

**同梱スクリプト**: [`swift_hohenberg_1d.py`](swift_hohenberg_1d.py)

## モデルの導出（現象論）

対流開始近傍などの有限波長パターンを表す現象論モデルとして、非保存の秩序変数 $u$ を用いる。周期領域の自由エネルギーを

$$
F[u]=\int_0^L\left[-\frac{r}{2}u^2+\frac12\bigl((1+\partial_{xx})u\bigr)^2+\frac14u^4\right]dx
$$

と置き、移動度を 1 とした勾配流 $\partial_tu=-\delta F/\delta u$ を採用する。線形項は波数 1 付近を選び、$-u^3$ が振幅を飽和させる。Cahn–Hilliard の保存ダイナミクスとは異なり、$\int u\,dx$ は一般に保存されない。

## 支配方程式

$$
\partial_t u=ru-(1+\partial_{xx})^2u-u^3.
$$

1D 周期領域 $[0,L)$。初期値は `0.04 * N(0,1)`、seed は 42。移流・外力・時間依存ノイズは含めない。

## 出典（原著・標準文献）

- Swift, J., & Hohenberg, P. C. (1977). Hydrodynamic fluctuations at the convective instability. *Physical Review A*, 15(1), 319–328. <https://doi.org/10.1103/PhysRevA.15.319>
- Cross, M. C., & Hohenberg, P. C. (1993). Pattern formation outside of equilibrium. *Reviews of Modern Physics*, 65(3), 851–1112. <https://doi.org/10.1103/RevModPhys.65.851>
- **Mathematica**: [`1.1.2.SHH1D.nb`](../../../../../Mathematica/1_continuous_scheme/1_3_biharmonic_term/swift_hohenberg/swift_hohenberg_1d/1.1.2.SHH1D.nb)

## 数値計算スキーム

- **空間**: 擬スペクトル法（`rfft` / `irfft`）、周期境界。角波数 $\kappa=2\pi m/L$ で $(1+\partial_{xx})^2\to(1-\kappa^2)^2$。
- **時間**: IMEX オイラー。線形部 $\hat L(\kappa)=r-(1-\kappa^2)^2$ を陰的、非線形 $-u^3$ を陽的に扱う:

$$
\hat u^{n+1}=\frac{\hat u^n-\Delta t\,\widehat{(u^n)^3}}{1-\Delta t\,\hat L(\kappa)}.
$$

- RK4 などの陽解法は $(1-\kappa^2)^2$ の剛性で大きい $\Delta t$ では不安定になるため採用しない。
- スナップショットは `n_steps // 600` ステップごとに保存。

## パラメータ一覧

`simulate_sh1d()` の既定値（`main()` は `r=0.35` を明示して呼ぶ。他は既定）。

| 識別子 | 記号 | 既定値 | 単位 | 意味 |
|--------|------|--------|------|------|
| `n` | $N$ | 256 | — | 格子点数 |
| `L` | $L$ | $8\pi$ | — | 領域長（波数 1 のモードが 4 周期入る） |
| `r` | $r$ | 0.35 | — | 制御パラメータ（分岐パラメータ） |
| `dt` | $\Delta t$ | 0.15 | — | 時間刻み |
| `n_steps` | — | 15000 | — | ステップ数（$T=2250$） |
| `seed` | — | 42 | — | 初期乱数シード |

## 数理解析

一様解 $u=0$ まわりの線形成長率は $\sigma(\kappa)=r-(1-\kappa^2)^2$。$r\gt 0$ で $|1-\kappa^2|\lt\sqrt r$ の帯が不安定になり、最不安定波数は $\kappa_*=1$（$L=8\pi$ では $m=4$）。弱非線形解析では単一モード $u\approx A\cos x$ の振幅が $A^2=4r/3$（$r=0.35$ で $A\approx 0.68$）に飽和する超臨界分岐となる。1D では空間周期解（2D の縞の断面に相当）だけが現れ、斑点（スポット）は 2D 以上で $u\mapsto -u$ 対称性を破る 2 次項があるときに問題になる（[`swift_hohenberg_2d`](../swift_hohenberg_2d/swift_hohenberg_2d.md)）。記号計算による縞・斑点の分岐解析ノート `1.1.2.SwiftHohenberg-StripeSpot.nb` は数値シミュレーションを含まないため移植しておらず、[`python/README.md`](../../../../README.md) の「スキップしたノートブック」表に記載している。

## 出力

- [`results/swift_hohenberg_1d.png`](results/swift_hohenberg_1d.png): 上段 $u(x,t)$ のヒートマップ、下段 6 時刻のスナップショット。

## 実行

```bash
cd python/1_continuous_scheme/1_3_biharmonic_term/swift_hohenberg/swift_hohenberg_1d
python3 swift_hohenberg_1d.py
```
