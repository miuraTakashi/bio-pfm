# Edwards–Wilkinson 1+1 次元（加法ノイズによる界面の粗化）

対応スクリプト: [`edwards_wilkinson.py`](edwards_wilkinson.py)。線形拡散と空間時間白色ノイズによる界面高さを計算する。関連: [KPZ](../kpz/kpz.md)。

## モデルの導出（現象論）

界面の勾配エネルギー $F=(\nu/2)\int(\partial_xh)^2dx$ を減らす非保存の勾配流に、ランダムな堆積を表すノイズを加える。周期境界では拡散項の積分はゼロだが、ノイズによって平均高さは揺らぐ。粗さの評価時に平均高さを除く。

## 支配方程式

$$
\partial_t h=\nu\partial_{xx}h+\eta(x,t),\qquad
\langle\eta(x,t)\eta(x',t')\rangle=\sigma^2\delta(x-x')\delta(t-t').
$$

周期領域 $[0,L)$、初期値 $h=0$。$\nu$ は平滑化の係数、$\sigma$ はノイズ強度。コードは無次元の値を用いる。

## 出典（原著・標準文献）

- Edwards, S. F., & Wilkinson, D. R. (1982). The surface statistics of a granular aggregate. *Proceedings of the Royal Society of London. A*, 381(1780), 17–31. <https://doi.org/10.1098/rspa.1982.0056>
- Family, F., & Vicsek, T. (1985). Scaling of the active zone in the Eden process on percolation networks and the ballistic deposition model. *Journal of Physics A: Mathematical and General*, 18(2), L75–L81. <https://doi.org/10.1088/0305-4470/18/2/005>
- **Mathematica**: [`Edwards-Wilkinson.nb`](../../../../Mathematica/1_continuous_scheme/1_5_stochastic_term/edwards_wilkinson/Edwards-Wilkinson.nb)

## 数値計算スキーム

周期中心差分と陽的オイラーによる更新:

$$
h_i^{n+1}=h_i^n+\nu\frac{h_{i+1}^n-2h_i^n+h_{i-1}^n}{\Delta x^2}\Delta t
+\sigma\sqrt{\frac{\Delta t}{\Delta x}}\xi_i^n,\qquad \xi_i^n\sim N(0,1).
$$

格子・時刻ごとのノイズは独立、増分の分散は $\sigma^2\Delta t/\Delta x$。既定の $\Delta t=\Delta x^2/(4\nu)$ は 1D 拡散 CFL 内。格子を変えても連続ノイズ強度 $\sigma^2$ を保つ。

## パラメータ一覧

`main()` の通常モードの値（関数 `simulate_edwards_wilkinson()` の既定と一致）。`EW_QUICK=1` の値は括弧内。

| 識別子 | 記号 | 既定値 | 単位 | 意味 |
|---|---|---|---|---|
| `nu` | $\nu$ | 0.01 | — | 平滑化係数 |
| `sigma` | $\sigma$ | 0.08 | — | ノイズ強度 |
| `L` | $L$ | 12 | — | 周期長 |
| `dx` | $\Delta x$ | 0.03（QUICK: 0.12） | — | 格子幅 |
| `n_steps` | — | 60000（QUICK: 800） | — | 積分ステップ数 |
| `record_every` | — | 400（QUICK: 40） | — | 記録間隔（ステップ） |
| `n_realizations` | — | 100（QUICK: 4） | — | 独立なノイズ系列の数 |
| `seed` | — | 42 | — | 乱数生成器の初期シード |
| `dt` | $\Delta t$ | `None` → 0.0225（QUICK: 0.36） | — | 未指定時は $\Delta x^2/(4\nu)$ |

短縮モードは実行・描画の確認用であり、通常モードと格子・物理終了時刻・標本数が異なる。

## 数理解析

以下は掲載する連続方程式からの導出。期待値はノイズ実現に関する平均、空間平均は $L^{-1}\int dx$ とする。

### フーリエ規約と Parseval の関係

$$
h_k=\frac1L\int_0^L h(x)e^{-ikx}dx,\qquad h(x)=\sum_{k=2\pi n/L}h_ke^{ikx}.
$$

$k\ne0$ で $\partial_th_k=-\nu k^2h_k+\eta_k$、$\langle\eta_k(t)\eta_{-k}(t')\rangle=(\sigma^2/L)\delta(t-t')$。実数場では $h_{-k}=h_k^*$ なので正負のモードは独立ではない。

$$
S_k(t)=\mathbb E|h_k(t)|^2=\frac{\sigma^2}{2\nu k^2L}(1-e^{-2\nu k^2t}).
$$

$$
\mathbb E W^2(t)=\mathbb E\left[\frac1L\int_0^L(h-\bar h)^2dx\right]=\sum_{k\ne0}S_k(t).
$$

このフーリエ規約では、モード和に追加の $1/L$ は掛けない。コードが描く `mean_w` は $\mathbb E W$ の標本平均であり、$\sqrt{\mathbb E W^2}$ とは区別する。

### 成長期と飽和

1D 無限領域の積分近似から

$$
\mathbb E W^2(t)=\frac{\sigma^2}{2\pi}\int_{-\infty}^{\infty}\frac{1-e^{-2\nu k^2t}}{2\nu k^2}dk
=\sigma^2\sqrt{\frac{t}{2\pi\nu}}.
$$

したがって成長期には $\sqrt{\mathbb E W^2}\propto\sigma\nu^{-1/4}t^{1/4}$ で、領域長には依存しない。有限周期領域では正負両モードを足すと

$$
\mathbb E W_{\rm sat}^2=2\sum_{n=1}^{\infty}\frac{\sigma^2L}{8\pi^2\nu n^2}
=\frac{\sigma^2L}{24\nu}.
$$

最小モードの緩和時間は $1/(\nu k_{\min}^2)=L^2/(4\pi^2\nu)$。構造因子の緩和時間はその半分である。各モードの平衡スペクトルは $S_k\propto k^{-2}$、振幅の RMS は $k^{-1}$。

Family–Vicsek 形は $W=L^\alpha f(t/L^z)$（係数は省略）。1D では $\alpha=1/2$, $\beta=1/4$, $z=2$ となり、成長期の $L$ 依存性は相殺する。2D の線形方程式でも $z=2$ だが、べき指数は $\alpha=\beta=0$ で、微視的カットオフを固定すると $\mathbb E W^2$ は成長期に $\log t$、飽和時に $\log L$ に比例する。$z$ を $0/0$ から求めない。

これらは連続式の結果である。有限格子・有限時間刻みではスペクトルと定常分散が変わるため、[定量検証](../../../scripts/validate_continuous.py) ではまず実際の離散更新のモード分散と比較する。図の $t^{1/4}$ 参照線は傾きを固定して振幅を合わせたもので、独立な指数推定ではない。

## 出力

- `results/edwards_wilkinson.png`: 最終プロファイル、各実現の粗さと平均、log-log 図。
- `results/edwards_wilkinson.json`: 実効設定・実行コマンド・Python・主要依存の版。
- `results/edwards_wilkinson.npz`: 記録時刻、各実現の粗さ、最終プロファイル。

短縮時は `results/quick/` に保存し、ギャラリー画像を上書きしない。`ATLAS_OUTPUT_DIR` を指定するとそのディレクトリを使う。

## 実行

```bash
cd python/1_continuous_scheme/1_5_stochastic_term/edwards_wilkinson
python3 edwards_wilkinson.py
```

| 環境変数 | 既定 | 意味 |
|---|---|---|
| `EW_QUICK` | 未設定 | `1` / `true` / `yes` で短縮モード（パラメータ表の QUICK 値。出力は `results/quick/`） |
| `ATLAS_OUTPUT_DIR` | 未設定 | 指定するとそのディレクトリへ出力（共通モジュール `atlas_runtime` が読む） |

画面のないサーバでは `MPLBACKEND=Agg` を併用する。実測環境と短縮時間は [検証記録](../../../continuous_validation.md) に記す。

## 2D pattern stock

- x-t plot を異なるシードで生成する。
