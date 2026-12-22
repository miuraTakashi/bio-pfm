# KPZ 1+1 次元（傾き依存成長と加法ノイズによる確率界面成長）

**同梱スクリプト**: [`kpz.py`](kpz.py)

## モデルの導出（現象論）

界面高さ $h$ は拡散で平滑化し、局所の傾きに依存する成長速度が $(\lambda/2)(\partial_xh)^2$ を与える。ランダムな堆積を加法ノイズとして表す。非線形項とノイズのため平均高さは保存されない。実装は 1D 周期領域上の固定格子デモである。

## 支配方程式

Kardar–Parisi–Zhang 界面成長:

$$
\frac{\partial h}{\partial t} = \nu \Delta h + \frac{\lambda}{2}(\nabla h)^2 + \eta(\mathbf{x},t).
$$

本実装は 1+1 次元（$\Delta\to\partial_{xx}$、$(\nabla h)^2\to(\partial_xh)^2$）、周期領域 $[0,L)$、初期値 $h=0$。コードでは $\nu$ を引数 `D`、$\lambda$ を `lam` と書く。

## 出典（原著・標準文献）

- Kardar, M., Parisi, G., & Zhang, Y.-C. (1986). Dynamic scaling of growing interfaces. *Physical Review Letters*, 56(9), 889–892. <https://doi.org/10.1103/PhysRevLett.56.889>
- **Mathematica**: [`KPZのコピー.nb`](../../../../Mathematica/1_continuous_scheme/1_5_stochastic_term/kpz/KPZのコピー.nb)（リポジトリ上のファイル名に従う）

### 公開実装との類似（コード出典の注記）

本スクリプトは上記 Mathematica ノートからの移植であり、下記ライブラリのソースを転載したものではない。1+1D KPZ の差分＋加法ノイズという構成は公開ソルバと近い。

- Zwicker, D. *py-pde* `KPZInterfacePDE`: <https://py-pde.readthedocs.io/en/latest/packages/pde.pdes.kpz_interface.html>

## 数値計算スキーム

空間は周期中心差分（`np.roll`）、時間は陽的オイラー。更新のノイズ増分は

$$
\Delta h_i^{\rm noise}=a\sqrt{\Delta t}\,\xi_i^n,\qquad \xi_i^n\sim U(-1,1),\quad a=\texttt{noise\_amp}.
$$

平均は 0、分散は $a^2\Delta t/3$。格子幅 $\Delta x$ に対し連続相関を $\langle\eta(x,t)\eta(x',t')\rangle=\sigma^2\delta(x-x')\delta(t-t')$ と読むなら $\sigma^2=a^2\Delta x/3$ となる。従来の固定格子の規約を維持しており、同じ `noise_amp` のまま格子を変えても連続ノイズ強度は一定にならない。

拡散の CFL は $\Delta t\le\Delta x^2/(2\nu)$。この条件だけで非線形項の安定性は保証しない。`dx`, `dt` は検証用の引数でも指定できる。

## パラメータ一覧

全てデモの無次元値。`main()` と関数 `simulate_kpz()` の既定は通常モードで一致する。

| 識別子 | 記号 | 既定値 | 単位 | 意味 |
|---|---|---|---|---|
| `domain_size` | $L$ | 10 | — | 周期長 |
| `dx` | $\Delta x$ | 0.01 | — | 格子幅（1000 点） |
| `D` | $\nu$ | 0.1 | — | 平滑化（拡散）係数 |
| `lam` | $\lambda$ | 2 | — | 非線形成長係数 |
| `noise_amp` | $a$ | $2\times10^{-6}$ | — | 一様乱数のノイズ振幅 |
| `dt` | $\Delta t$ | `None` → 0.00025 | — | 未指定時 $\Delta x^2/(4\nu)$ |
| `n_steps` | — | 10000（QUICK: 3000） | — | ステップ数 |
| `n_saves` | — | 50（QUICK: 30） | — | 記録回数の目安 |
| `seed` | — | 42 | — | 乱数シード |

## 数理解析

粗さは $W=\sqrt{\operatorname{Var}_x(h)}$。1+1 次元の KPZ 成長期の予測 $W\propto t^{1/3}$ と、分散の予測 $\operatorname{Var}(h)\propto t^{2/3}$ は区別する（原著参照）。本デモの単一実現・有限時間・小さいノイズで普遍的な成長期に入るとは限らない。

図の傾きは正時刻の記録点の後半を使う単一実現の参考フィットであり、指数の検証や信頼区間ではない。複数 seed の弱ノイズ検証は [定量検証スクリプト](../../../scripts/validate_continuous.py) で行い、線形極限の統計と照合する。普遍指数の精密推定には、独立実現を増やし、成長期の時間窓・有限サイズ効果を別に検証する必要がある。

## 出力

- `results/kpz.png` — $h(x,t)$ カイモグラフ、複数時刻の $h(x)$、平均高さ $\langle h\rangle(t)$（界面の進行）、最終プロファイル、$\mathrm{Var}(h)$ と log-log スケーリング
- `results/kpz.json` — 実効設定・実行環境
- `results/kpz.npz` — 時刻・分散・高さ履歴

短縮実行（`KPZ_QUICK=1`）は `results/quick/` に分離し、ギャラリー画像を上書きしない。

## 実行

```bash
cd python/1_continuous_scheme/1_5_stochastic_term/kpz
python3 kpz.py
```

| 環境変数 | 既定 | 意味 |
|----------|------|------|
| `KPZ_QUICK` | 未設定 | `1` / `true` / `yes` で短縮積分（スモークテスト用、3000 歩・記録目安 30） |
| `ATLAS_OUTPUT_DIR` | 未設定 | 指定するとそのディレクトリへ出力（共通モジュール `atlas_runtime` が読む） |

## 2D pattern stock
- x-t plotで100%
