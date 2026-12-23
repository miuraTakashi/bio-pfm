# nematic_tensor — 2D ネマティック秩序テンソル場の緩和（Landau–de Gennes 型勾配流）

> **原モデル**: Landau–de Gennes theory (de Gennes & Prost 1993)。このページはその再実装と解説です（文献は出典の節を参照）。

![nematic_tensor の代表的な出力](figures/nematic_tensor__k-0p1__field-director__case-streamlines.png)

対応スクリプト: [`nematic_tensor.py`](nematic_tensor.py)。  
出力は `results/` 以下の **PNG 1 枚**と **GIF 1 枚**のみ（`nematic_tensor_streamlines_linewidth_timeseries.png`, `nematic_tensor_streamlines_linewidth.gif`）。

## モデルの導出（現象論）

液晶・細胞配向では **テンソル秩序変数** $Q$ が空間的に変調する。

- **仮説**: 自由エネルギー $F[Q,\nabla Q]$（Landau–de Gennes）を最小化しつつ緩和。
- **構成**: 流体力学的結合を省略し、$\partial_t Q = -\Gamma\thinspace\delta F/\delta Q$ 型の勾配流（$\Gamma$ は移動度、コードでは 1 に吸収）。
- 次節はこの勾配流を 2D の独立 2 成分で書いた秩序テンソル方程式。

## 支配方程式

2D での対称トレースレス秩序テンソル $Q$ を、独立成分 $(Q_{11}, Q_{12})$ のみで書く表現（$Q_{22}=-Q_{11}$）に対し、

$$
\frac{\partial Q_{11}}{\partial t}
= r\thinspace\phi\thinspace Q_{11} - 2u\thinspace(Q_{11}^2+Q_{12}^2)\thinspace Q_{11} + K\thinspace\Delta Q_{11},
$$

$$
\frac{\partial Q_{12}}{\partial t}
= r\thinspace\phi\thinspace Q_{12} - 2u\thinspace(Q_{11}^2+Q_{12}^2)\thinspace Q_{12} + K\thinspace\Delta Q_{12}.
$$

を周期境界（`np.roll` による 5 点ラプラシアン）のもと、陽的オイラーで積分している。

- **境界条件**: 周期境界。
- **初期条件**: $Q_{11},Q_{12}$ の各格子点に独立な標準正規乱数（`np.random.default_rng()`、シード固定なしのため実行ごとに異なる）。

- **線形項** $r\phi\thinspace Q_{ij}$: 有効温度に相当する係数（等方相／秩序相の傾きを与える Landau 型の最低次）。 $r\phi\gt 0$ で等方相 $Q=0$ が不安定化して秩序相（$|Q|^2=r\phi/(2u)$）が現れ、$r\phi\lt 0$ では等方相が線形安定。**既定値 $r\phi=-0.1\times0.1=-0.01\lt 0$ では秩序は成長せず、初期配向が減衰・平滑化する様子を見るデモ**になる。
- **立方飽和項** $-2u|Q|^2 Q_{ij}$（$|Q|^2=Q_{11}^2+Q_{12}^2$）: $|Q|^4$ 型の体積自由エネルギーから来る勾配流の形に対応する、秩序変数の飽和・安定化。
- **拡散項** $K\Delta Q_{ij}$: 一弾性定数近似の勾配エネルギー（Frank エネルギーの等方化した形）。

可視化では $(Q_{11},Q_{12})$ を **streamplot のベクトル場**として描いている（$(Q_{11},Q_{12})=S(\cos2\theta,\sin2\theta)$ なので、流線の接線方向はディレクター角 $\theta$ ではなく **$2\theta$** を表す。ディレクターの向きそのものを描くには角度を半分にする必要がある；線幅は $|Q|$ に比例）。これは速度場の流線ではない（スクリプト docstring 同様）。

## 数値計算スキーム

- **空間**: 正方形領域 $[0,L]^2$、等間隔格子、周期境界の 5 点ラプラシアン。
- **時間**: 陽的オイラー。`dt` は拡散安定の目安 `dt ≲ dx²/(4K)` に対して選ぶ（実行時に目安を表示）。

## パラメータ一覧

スクリプト先頭のモジュール定数（`main()` なし）。

| 識別子 | 記号 | 既定値 | 単位 | 意味 |
|--------|------|--------|------|------|
| `L` | $L$ | 12.8 | — | 正方形領域の一辺 |
| `r` | $r$ | −0.1 | — | 線形係数（$r\phi$ の形で使用） |
| `u` | $u$ | 1 | — | 立方飽和項の強さ |
| `phi` | $\phi$ | 0.1 | — | 線形項のスケール |
| `K` | $K$ | 0.1 | — | 拡散（一弾性定数）係数 |
| `T` | $T$ | 5.0 | — | 実時間の終端（$t\in[0,T]$） |
| `dx` | $\Delta x$ | 0.1 | — | 空間刻み（格子数 $n=L/\Delta x=128$） |
| `dt` | $\Delta t$ | 0.01 | — | 時間刻み（`N_STEPS` $=T/\Delta t=500$） |
| `nOutput` | — | 6 | — | 保存する時間スナップショット数（$t=0$ を含む） |
| `FIG_DPI` | — | 150 | — | PNG / GIF の解像度 |

## 出典（原著・標準文献）

### 教科書・総説

- **de Gennes, P. G. & Prost, J.** (1993). *The Physics of Liquid Crystals*（2nd ed.）. Oxford University Press. <https://doi.org/10.1093/oso/9780198520245.001.0001>
  ネマティックの秩序変数、弾性（Frank）、揺らぎの章で、ディレクター表示とテンソル表示の物理的背景が整理されている。
- **Virga, E. G.** (1994). *Variational Theories for Liquid Crystals*. Chapman & Hall. <https://doi.org/10.1007/978-1-4899-2867-2>
  連続体理論の変分構造（弾性＋体積）を厳密に扱う文献。

### Landau–de Gennes モデルとダイナミクス

- **Beris, A. N. & Edwards, B. J.** (1994). *Thermodynamics of Flowing Systems: With Internal Microstructure*. Oxford University Press. <https://doi.org/10.1093/oso/9780195076943.001.0001>
  配向テンソルに対する熱力学的整合な時間発展方程式（流れと結合した一般形）の古典的参照。
- **Sonnet, A. M., Kilian, A. & Hess, S.** (1995). Alignment tensor versus director: description of defects in nematic liquid crystals. *Physical Review E* **52**(1), 718–722. <https://doi.org/10.1103/PhysRevE.52.718>
  テンソル秩序変数の不可逆熱力学とディレクター記述の関係。

### 元ノート

- スクリプト docstring にあるとおり、元は `nematicTensor2D.ipynb` 系のデモ。本リポジトリの `Mathematica/` 配下に同名 `.nb` が無い場合は外部ノート由来の名称の可能性がある。

## 数理解析

- 本実装は完全な Leslie–Ericksen 方程式や流体力学との結合ではなく、**空間一様な係数を持つ Landau 型体積項＋等方拡散**による、秩序テンソル成分の簡略化された時間発展モデルである。
- 厳密な自由エネルギー最小化や Q の固有値拘束（物理的な $Q$ の許容範囲）をコード上で強制していない点に注意（デモ用の最小式）。

## 出力

`results/` に保存:

- `nematic_tensor_streamlines_linewidth_timeseries.png` — 保存フレーム $k=0,\dots,5$ の $(Q_{11},Q_{12})$ 流線（線幅 $\propto|Q|$）を並べた時系列図。
- `nematic_tensor_streamlines_linewidth.gif` — 同じ流線表示のアニメーション（10 fps）。

## 実行

```bash
cd python/1_continuous_scheme/1_1_diffusion_term/nematic_tensor
python3 nematic_tensor.py
```

環境変数は読まない。


## 2D pattern stock

- 流線表示とベクトル場表示をそれぞれ50% 異なる初期ランダム条件で
