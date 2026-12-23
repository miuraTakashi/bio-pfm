# L システム（2D 再帰二分岐による植物様樹形の生成）

> **原モデル**: Lindenmayer (1968)。このページはその再実装と解説です（文献は出典の節を参照）。

![l_system の代表的な出力](figures/l_system__left_angle-m60__right_angle-60__scale_left-0p8__scale_right-0p8__field-branches__case-wide-60.png)

対応スクリプト: [`l_system.py`](l_system.py)。

回転角・長さ比の異なる 6 つの二分岐規則で 8 世代の樹形を生成し、線幅–本数の両対数関係を示す。

## モデルの導出（現象論）

**L-system**（Lindenmayer system）は、文字列の並列書き換え（production）とタートル幾何解釈で **分枝パターン**（植物等）を生成する形式体系。本スクリプトは文字列書き換えそのものは実装せず、それと等価な **幾何的な再帰分枝規則**（各枝から回転・縮小した 2 本の子枝を生成）を直接反復する。

- **仮説**: 枝は先端で必ず 2 本に分かれ（二分岐）、子枝は親枝の向きを一定角だけ回転し、一定比で短く・細くなる。連続 PDE ではない。
- **構成**: 初期枝（幹）＋分枝規則（左右の回転角・長さ比・太さ減衰）。L-system の記法では、括弧付き D0L 系 $F\to F[+F][-F]$ 型の規則に、各枝の長さ・太さ縮小を付けたものに相当する（長さ・線幅を枝の属性に持つ parametric L-system 的解釈）。
- **ゆらぎ**: 各分枝の回転角に約 5%（相対標準偏差）のガウス揺らぎを入れる。
- 次節の再帰規則が離散的形態生成モデル。

## 離散モデル

各枝を 3 つ組 $(\mathbf{p},\mathbf{v},t)$（始点・方向ベクトル（長さ込み）・線幅）で表す。初期枝は $\mathbf{p}=(0,0)$、$\mathbf{v}=(0,1)$、$t=0.1$。

1 世代ごとに、現在の全末端枝 $(\mathbf{p},\mathbf{v},t)$ を線分 $[\mathbf{p},\mathbf{p}+\mathbf{v}]$ として確定し、終点 $\mathbf{p}'=\mathbf{p}+\mathbf{v}$ から 2 本の子枝を生成する:

$$
(\mathbf{p}',\thickspace r_L R(\theta_L\thinspace\xi_L)\thinspace\mathbf{v},\thickspace t/\beta),\qquad
(\mathbf{p}',\thickspace r_R R(\theta_R\thinspace\xi_R)\thinspace\mathbf{v},\thickspace t/\beta)
$$

ここで $R(\cdot)$ は 2D 回転行列、$\theta_L,\theta_R$ は左右の基準回転角、$r_L,r_R$ は長さ比、$\beta$ は太さ減衰率、$\xi_{L,R}=1+\epsilon\thinspace Z$（$Z\sim\mathcal{N}(0,1)$、$\epsilon$ = `jitter_ratio`）は角度の乗法的揺らぎ。`n_gen` 世代反復後、残った末端枝も線分として加える。

世代 $k$（$k=0,\dots,n_{\mathrm{gen}}$）の枝は $2^k$ 本で、線幅はすべて $t_k=0.1/\beta^k$。総線分数は $2^{n_{\mathrm{gen}}+1}-1$（既定 511 本）。

## 出典（原著・標準文献）

- Lindenmayer, A. (1968). Mathematical models for cellular interactions in development I. Filaments with one-sided inputs. *Journal of Theoretical Biology*, 18(3), 280–299. <https://doi.org/10.1016/0022-5193(68)90079-9>
- Lindenmayer, A. (1968). Mathematical models for cellular interactions in development II. Simple and branching filaments with two-sided inputs. *Journal of Theoretical Biology*, 18(3), 300–315. <https://doi.org/10.1016/0022-5193(68)90080-5>
- Prusinkiewicz, P., & Lindenmayer, A. (1990). *The Algorithmic Beauty of Plants*. Springer-Verlag, New York. <https://doi.org/10.1007/978-1-4613-8476-2>
- **Mathematica**: `L-system.nb`

### 公開実装との類似（コード出典の注記）

本スクリプトは上記 Mathematica ノートからの移植であり、下記サイトのソースを転載したものではない。下記は `F`/`+`/`-`/`[`/`]` の文字列書き換え＋スタック解釈による実装で、本スクリプト（文字列を使わず枝の 3 つ組を直接再帰生成）とは手順が異なるが、生成される二分岐樹の幾何は同種である。

- Rocha, L. M. *Lab 2: Lindenmayer Systems*（分岐記号のスタック解釈）: <https://casci.binghamton.edu/academics/i-bic/lab2/>

## 数値計算スキーム

- 文字列は用いず、末端枝のリストを世代ごとに置き換える反復（幅優先）。各枝は NumPy 配列の $(\mathbf{p},\mathbf{v})$ と線幅 $t$。
- 回転角の揺らぎは子枝ごとに独立な正規乱数（`numpy.random.default_rng`）。各パネルのシードは主 RNG（seed 42）から引いた整数＋パネル番号。
- 描画は `LineCollection`。線幅は $\max(80\thinspace t,\thinspace0.2)$ pt。

## パラメータ一覧

`generate_tree` の既定値:

| 識別子 | 記号 | 既定値 | 単位 | 意味 |
|--------|------|--------|------|------|
| `n_gen` | $n_{\mathrm{gen}}$ | 8 | — | 分枝世代数 |
| `angle_left` | $\theta_L$ | $-\pi/6$（$-30^\circ$） | — | 左子枝の回転角 |
| `angle_right` | $\theta_R$ | $\pi/6$（$+30^\circ$） | — | 右子枝の回転角 |
| `scale_left` | $r_L$ | 0.8 | — | 左子枝の長さ比 |
| `scale_right` | $r_R$ | 0.8 | — | 右子枝の長さ比 |
| `thickness_decay` | $\beta$ | 1.5 | — | 線幅の世代あたり減衰（$t\to t/\beta$） |
| `jitter_ratio` | $\epsilon$ | 0.05 | — | 回転角の相対揺らぎ（標準偏差） |
| `rng` | — | `None` → `default_rng(42)` | — | 乱数生成器（`main()` はパネルごとに別シード） |

`main()` は `TREE_CONFIGS` の 6 パラメータセットを比較する（いずれも `n_gen=8`、`jitter_ratio=0.05`、`thickness_decay=1.5`）:

| ラベル | $\theta_L$ | $\theta_R$ | $r_L$ | $r_R$ |
|---|---:|---:|---:|---:|
| Symmetric ±20° | $-20^\circ$ | $+20^\circ$ | 0.8 | 0.8 |
| Symmetric ±30° (original) | $-30^\circ$ | $+30^\circ$ | 0.8 | 0.8 |
| Symmetric ±45° | $-45^\circ$ | $+45^\circ$ | 0.8 | 0.8 |
| Wide ±60° | $-60^\circ$ | $+60^\circ$ | 0.8 | 0.8 |
| Asymmetric −15° / +45° | $-15^\circ$ | $+45^\circ$ | 0.85 | 0.75 |
| Asymmetric −40° / +20°, scale 0.9/0.65 | $-40^\circ$ | $+20^\circ$ | 0.9 | 0.65 |

## 数理解析

- 形式言語としての L 系の性質（D0L, OL 等）は理論 CS と関連。
- **太さ–本数関係**: 世代 $k$ の枝は本数 $N_k=2^k$、線幅 $t_k=t_0\beta^{-k}$ なので $N\propto t^{-\ln 2/\ln\beta}$（$\beta=1.5$ で指数 $\approx -1.71$）。この関係は回転角・長さ比・揺らぎに依存しないため、`results/l_system_thickness_count_loglog.png` の 6 曲線は両対数で同じ直線上に重なる。

## 出力

- `results/l_system.png` — 6 パラメータセットの樹形（2×3 パネル、各 8 世代＋5% 角度揺らぎ）
- `results/l_system_thickness_count_loglog.png` — 線幅と本数の関係（両対数）

## 実行

出力先はスクリプトのフォルダの `results/`（実行ディレクトリに依存しない）。

```bash
cd python/2_discrete_scheme/2_3_edge_base/l_system
python3 l_system.py
```
