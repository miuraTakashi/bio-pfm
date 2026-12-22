# phase_field_branching_3d — 3D 分枝形態形成フェーズフィールド（球＋摂動からの成長、皺と枝の形態選択）

対応スクリプト: [`phase_field_branching_3d.py`](phase_field_branching_3d.py)（2D 版: [`../2d/phase_field_branching.md`](../2d/phase_field_branching.md)）。

関連スクリプト: [`phase_field_branching_3d_eps_scan.py`](phase_field_branching_3d_eps_scan.py)（ε 走査）、[`phase_field_branching_3d_mobility.py`](phase_field_branching_3d_mobility.py)（移動度ゲート）、[`_make_mobility_rotate_gifs.py`](_make_mobility_rotate_gifs.py)（回転 GIF）。

## モデルの導出（現象論）

2D 版（[`../2d/phase_field_branching.md`](../2d/phase_field_branching.md) の「モデルの導出」）と同じ仮説に基づく。

- 組織（$u\approx1$）と外部（$u\approx0$）をフェーズフィールド $u$ で表し、Allen–Cahn 型の非保存緩和で界面を作る（曲率を減らす方向に動く）。
- 外部で供給され組織で抑えられる拡散シグナル $v$ が、$u$ の双安定しきい値をずらして界面を前進させる。突き出た部分ほど $v$ を受け取りやすい正のフィードバック（Mullins–Sekerka 型の拡散律速不安定）が曲率による安定化と競合し、分枝が生じる。
- 3D では界面の凹凸が「膜状の皺（ラメラ）」と「管状の枝（チューブ）」のどちらになるかが新たな問題になる。これを調べるため、$(u,v)\to(1-u,1-v)$ 対称性を破る対照パラメータ $a$ を反応項のしきい値に加える（$a=0$ が元モデル）。

## 支配方程式

2D 版と同じ 2 場系を 3D 周期箱で解く。

$$
u_t = d_u\Delta u + u(1-u)(u+v-1-a),\qquad v_t = d\,\Delta v + 1-u-v,\qquad d_u=\varepsilon^2 d .
$$

既定値: $\varepsilon=0.2,\ d=0.1,\ \Delta t=0.5,\ \Delta x=0.1,\ n=256^3\ (L=25.6)$。
初期条件: 半径 $R_0=1$ の球に、点ごとに一様乱数 $\pm1$ 格子の半径摂動（2D 版と同じ作り方）、$v=0$。

## 出典（原著・標準文献）

- Kobayashi, R. (1993). Modeling and numerical simulations of dendritic crystal growth. *Physica D* **63**(3–4), 410–423. <https://doi.org/10.1016/0167-2789(93)90120-P>
- Karma, A., & Rappel, W.-J. (1998). Quantitative phase-field modeling of dendritic growth in two and three dimensions. *Physical Review E* **57**(4), 4323–4349. <https://doi.org/10.1103/PhysRevE.57.4323>
- Mullins, W. W., & Sekerka, R. F. (1964). Stability of a planar interface during solidification of a dilute binary alloy. *Journal of Applied Physics* **35**(2), 444–451. <https://doi.org/10.1063/1.1713333>
- アトラス内: 2D 版 [`phase_field_branching`](../2d/phase_field_branching.md)（Mathematica ノート `1.1.8.BranchingPhaseField.nb` 準拠）。$a$ の導入・シャープ界面解析・移動度ゲートは本アトラスでの拡張で、上記文献の式と 1 対 1 で同一視するものではない。

## 数値計算スキーム

2D 版と同じく、反応項は陽的、拡散項はスペクトル陰的に扱う。

$$
\hat u^{n+1} = \frac{\widehat{u^n+\Delta t\,f(u^n,v^n)}}{1+\Delta t\,d_u\lambda_h(\mathbf k)},\qquad
\lambda_h=\sum_{i=1}^3\frac{2-2\cos k_i\Delta x}{\Delta x^2}
$$

（7 点ラプラシアンの記号。.nb の `1/Fourier[kernel]` と同値で、numpy の kernel-FFT 版との差は 20 ステップで $\max|\Delta u|=8.9\times10^{-7}$。）

### 高速化（1 ステップあたり）

| backend | 128³ | 256³ |
|---|---|---|
| numpy float64（2D 版と同じ書き方） | 52.5 ms | 619 ms |
| scipy.fft float32, workers, u・v バッチ | 13.0 ms | 142 ms |
| torch CPU float32 | 6.0 ms | 163 ms |
| torch CUDA float32 | 0.52 ms | 12.4 ms |
| torch CUDA + `torch.compile` | 0.28 ms | **7.6 ms** |

256³ では numpy 比で約 80 倍。本計算（診断込み）は 14 ms/step で、$a=0$ の 3250 ステップに 46 秒、$a=0.06$ の 12000 ステップに 169 秒かかった。

![benchmark](results/phase_field_branching_3d_benchmark.png)

## パラメータ一覧

`Params3D` の既定値（`phase_field_branching_3d.py`）。

| 識別子 | 記号 | 既定値 | 単位 | 意味 |
|--------|------|--------|------|------|
| `n` | $n$ | 256 | — | 1 辺の格子数（$n^3$、`--n` で変更、`--quick` で 128） |
| `dx` | $\Delta x$ | 0.1 | — | 格子間隔（$L=n\Delta x=25.6$） |
| `eps` | $\varepsilon$ | 0.2 | — | 界面幅（$d_u=\varepsilon^2 d$） |
| `d` | $d$ | 0.1 | — | $v$ の拡散係数 |
| `a` | $a$ | 0.0（対照計算は `--a-control` 0.06） | — | 対称性を破るしきい値シフト |
| `dt` | $\Delta t$ | 0.5 | — | 時間刻み |
| `n_steps` | — | 12000（`--quick` で 3000） | — | 最大ステップ数（前線が境界に達すると停止） |
| `r0` | $R_0$ | 1.0 | — | 初期球の半径 |
| `noise` | — | 1.0 | — | 格子点ごとの半径揺らぎ $U(-1,1)$（格子単位） |
| `seed` | — | 42 | — | 乱数シード |

走査スクリプトの既定: `phase_field_branching_3d_eps_scan.py` は $a=0.06$、`--n 256`、`--steps 12000`、`--backend torch_cuda`。`phase_field_branching_3d_mobility.py` は $a\in\{0.03,0.04,0.06\}$、$\ell_w$ はゲートなし・1.5・2.5、`--n 256`、`--steps 16000`、$w_c=0.8\,\varphi_{\rm lamella}(a)$、$\delta=0.1\,w_c$。

## 数理解析（予測）

![analysis](results/phase_field_branching_3d_analysis.png)

**シャープ界面極限。** $u$ の界面は進行波解 $u=\tfrac12(1+\tanh(\xi/2\sqrt{2d_u}))$ で、速度は $c=\sqrt{2d_u}$。
法線速度は

$$
V_n = c\,(v_I-\tfrac12-a) - d_u H,
$$

$v$ は遮蔽拡散長 $\ell=\sqrt d$ をもつ遮蔽 Poisson 方程式 $\ell^2\Delta v = v-\mathbb 1_{u=0}$ に従う。

1. **平面界面**:
   $\sigma(k)=\dfrac{c}{2\ell}\Bigl(1-\dfrac1{\sqrt{1+k^2\ell^2}}\Bigr)-d_u k^2$。
   長波長で不安定になる条件は $\Gamma=2\sqrt2\,\varepsilon<1$ で、既定値では $\Gamma=0.566$ となり**不安定**。
   最大成長波数は $k^*_{\rm sharp}=2.15$（$\lambda=2.92$）。
   1D 定常界面の線形化固有値（拡散界面）では $k^*=2.5$（$\lambda=2.51$）、$\sigma_{\max}=0.0135$。
   界面幅と $\ell$ の比 $\sqrt2\varepsilon$ が小さくないため、拡散界面の方がやや不安定になる。
2. **球**: 修正球 Bessel 関数 $i_l,k_l$ を用いると、$v_I=s/(p+s)$（$p=i_0'/i_0,\ s=-k_0'/k_0$ を $R/\ell$ で評価）。
   $\dot R=c(v_I-\tfrac12-a)-2d_u/R$ で、$a=0$ では $\dot R(R_0{=}1)=0.0060$ と膨張する。
   球面調和モード $l$ の成長率は
   $\sigma_l = c\,[p\,v_I/\ell - 1/(\ell W_l)] - d_u(l-1)(l+2)/R^2$
   （$W_l=i_l'/i_l-k_l'/k_l$、並進モードについて $\sigma_1=0$ が厳密に成り立つ）。
   支配的な次数は $l^*\approx k^*R$ に従って増えていくので、表面は「次々と新しい凹凸を生む」成長になる。
3. **枝か皺か（非線形の選択）**: $a=0$ では $(u,v)\to(1-u,1-v)$ の対称性があり、振幅方程式に 2 次項が現れない。
   そのためストライプ（3D ではラメラ＝**皺・膜**）が選択され、体積分率は $\varphi\to1/2$ になる。
   $a\ne0$ では 2 次項が生じて**スポット／チューブ（枝）**が選ばれる。
   ラメラの界面条件 $v_I=\tfrac12+a$ から、$\varphi(a{=}0.06)=0.264$ と予測される。

**予測:** $a=0$ では球が膨張しながら $\lambda\approx2.5$–$2.9$ の**皺（膜状ラメラ）**が伸び、$\varphi\approx0.5$ になる。$a=0.06$ では球はほぼ膨張せず、先端から**枝（チューブ）**が伸び、$\varphi\approx0.26$ になる。

## 結果（256³）

![evolution](results/phase_field_branching_3d_evolution.png)

![validation](results/phase_field_branching_3d_validation.png)

![morphology](results/phase_field_branching_3d_morphology.png)

| 指標 | $a=0$ | $a=0.06$ |
|---|---|---|
| 平均前線半径（終状態） | 9.3（t=1625 で境界に到達し停止） | 7.0（t=6000） |
| 殻内の $u{=}1$ 体積分率 $\varphi$（予測） | **0.505**（0.5） | **0.215**（0.264） |
| 界面の平均曲率 $H/k^*$ の中央値 | −0.04（ほぼ極小曲面的） | +0.68（凸） |
| 鞍点面 $K\lt0$ / 凸面 $K\gt0$ の割合 | 0.37 / 0.08 | 0.45 / 0.46 |
| $u{=}1$ 相の中軸: 膜 / 管 | **0.64 / 0.36** | **0.19 / 0.81** |

- **$a=0$: 皺（ラメラ）。** 初期の凹凸は $l$ の低いモードから成長し（$t=500$ で 4 葉形）、その後、膜状の $u=1$ 層と $u=0$ 層が交互に積み重なる迷路状の皺になった。両相とも中軸は膜が優勢で（0.64 と 0.60）、$H\approx0$ で鞍点面が多い点も、厚さ一定の曲がったラメラであることを示している。$\varphi=0.505$ は予測の 1/2 と一致した。
- **$a=0.06$: 枝（チューブ）。** 平均半径はしばらく増えないまま（$\dot R$ の予測 0.0007 とおおむね整合）、少数のチューブが伸びて曲がり（$t=2000$）、その先端分裂を繰り返して枝の網目が外へ広がった。$u=1$ 相の中軸は 81% が管で、曲率は $H>0$、$K\approx0$ の円柱的な面と $K>0$ の先端が主体になった。$\varphi=0.215$ は予測 0.264 よりやや小さい。曲率で太さが削られる分、ラメラ近似より細くなったと解釈できる。
- **支配的な次数 $l_{\rm dom}(R)$。** $l^*=k^*R$ の直線（シャープ界面／拡散界面）の近くで増えていく。$a=0$ は予測よりやや低い側、$a=0.06$ はやや高い側に分布した。
- **限界。** 線形段階の成長率をモードごとに定量比較する部分（validation 図の中央下）は、初期摂動が格子スケールで大きいためノイズに埋もれており、定量比較としては弱い。形態の判定（皺か枝か）と $\varphi$ の予測は、明瞭に検証できた。

## 表面張力を強めると枝の蛇行は減るか（ε 走査, a=0.06）

スクリプト: [`phase_field_branching_3d_eps_scan.py`](phase_field_branching_3d_eps_scan.py)

**予測。** 中心線の曲げは表面積をほぼ変えず（摂動の 2 次）、先端の向きは $\sigma_1=0$ で中立である。そのため $\varepsilon$ を上げて表面張力 $d_u$ を強めても、蛇行（半径単位）は減らない。円柱側面の静止条件 $c\,(v_{\rm cyl}(\rho)-\tfrac12-a)=d_u/\rho$（$v_{\rm cyl}=s/(p+s)$、$p=I_1/I_0$、$s=K_1/K_0$）と、先端速度 $V_{\rm tip}=\dot R_{\rm sphere}(\rho)$ から、$\varepsilon\approx0.25$ で $V_{\rm tip}<0$ となり伸長が止まる。

**実験。** 次の二通りで計算し、3D 骨格を枝セグメントに分けて、屈曲度 $\tau$ と接線相関の持続長 $\ell_p/\rho$ を測った。
- 球から開始: $\varepsilon=0.20$–$0.23$
- 途中で切替: $\varepsilon=0.20$ で $t=2500$ まで育てた状態から $\varepsilon\to0.20/0.24/0.26/0.28$ に切り替えて $t=3000$ 継続

![eps scan](results/phase_field_branching_3d_eps_scan.png)

| 条件 | 結果 | $\ell_p/\rho$ | 前線速度（理論 $V_{\rm tip}$） |
|---|---|---|---|
| 球から開始, ε=0.20 | 蛇行する枝網 | 4.7 | 0.0020（0.0027） |
| 球から開始, ε=0.21 | 蛇行する枝網（小） | 3.7 | 0.0012（0.0024） |
| 球から開始, ε=0.22 | 小さな枝の塊 | （セグメント不足） | 0.0011（0.0020） |
| 球から開始, ε=0.23 | 1 本の棒で停止 | — | −0.0002（0.0015） |
| 切替 ε→0.24 | 既存の枝が**とぐろ状**に巻く（τ≈20） | 5.9 | 体積はほぼ一定 |
| 切替 ε→0.26 | **数珠状に切れて液滴化**（体積の 100% が液滴） | — | 縮小 |
| 切替 ε→0.28 | 消滅 | — | — |

- 成長が続く範囲（ε≤0.22）では、$\ell_p/\rho\approx4$–$5$ で変わらず、蛇行は減らない（予測どおり）。
- 伸長が止まる ε は、計算では約 0.23 で、シャープ界面理論の 0.25 より少し小さい（拡散界面補正）。
- 止まった後は、まっすぐになるのではなく、巻く（0.24）、玉になる（0.26）、消える（0.28）のいずれかになる。
- **外れた予測:** チューブ半径は理論では ε とともに細くなるはずが、実測では 0.50→0.58 とわずかに太くなった。界面幅と半径の比が 0.7–0.8 と大きく、シャープ界面での半径評価が成り立たないためと考えられる。

結論として、この系で枝をまっすぐにするには表面張力ではなく、場の非局所性（保存的に消費される拡散場による先端選択と勾配による向き付け）か、幹の凍結が必要である。

## 移動度ゲート（粗視化密度場）による幹の凍結

スクリプト: [`phase_field_branching_3d_mobility.py`](phase_field_branching_3d_mobility.py)

**定式化。** $u$ を長さ $\ell_w$ で粗視化した密度 $w=(1-\ell_w^2\Delta)^{-1}u$ を用意し、界面の更新に移動度

$$
M(w)=\tfrac12\bigl[1-\tanh\bigl((w-w_c)/\delta\bigr)\bigr]
$$

をかける（数値では半陰解法で得た $u^*$ に対し $u^{n+1}=u^n+M(w^n)(u^*-u^n)$）。閾値は $w_c=0.8\,\varphi_{\rm lamella}(a)$。

**予測。**
1. $\nabla M$ が外向き → 先端の向きに復元力（緩和長 $\sim\ell_w$）→ 動径整列・持続長の増加。
2. 内部凍結 → とぐろ巻き・側方出芽・融合ループの抑制。
3. 二分岐には先端半球の $l=2$ 不安定（$\sigma_2>0>\sigma_3$）が必要 → $a\approx0.03$。

**実験。** $a\in\{0.03,0.04,0.06\}$ とゲート（なし、$\ell_w=1.5$、$\ell_w=2.5$）の組合せ 9 通り（256³）。

![mobility scan](results/phase_field_branching_3d_mobility_scan.png)

![mobility metrics](results/phase_field_branching_3d_mobility_metrics.png)

| 条件 | ⟨\|t·r̂\|⟩ | ℓp/ρ | Y 分岐率 | ループ数 b₁ |
|---|---|---|---|---|
| a=0.03, なし | 0.55 | 6.6 | 0.20 | 34 |
| a=0.03, ℓ_w=1.5 | **0.78** | **14.8** | **0.75** | **0** |
| a=0.03, ℓ_w=2.5 | 0.55 | 11.6 | 0.25 | 29 |
| a=0.04, なし | 0.63 | 7.6 | 0.30 | 31 |
| a=0.04, ℓ_w=1.5 | **0.71** | **9.8** | **1.00** | **4** |
| a=0.04, ℓ_w=2.5 | 0.61 | 9.1 | 0.29 | 27 |
| a=0.06, なし | 0.63 | 4.7 | 0.61 | 7 |
| a=0.06, ℓ_w=1.5 | 0.62 | 8.2 | 0.67 | 2 |
| a=0.06, ℓ_w=2.5 | 0.64 | 4.8 | 0.59 | 8 |

- **ℓ_w=1.5 が効く。** 動径整列と持続長が上がり、ループがほぼ消え、3 分岐点のうち Y 字の割合が上がる（予測 1・2 と整合）。
- **最良は a=0.04, ℓ_w=1.5**（スコア = Y率 × (整列−0.5)）。a=0.03 でも整列・持続長は最大だが、膜寄り（frac_sheet≈0.5）で分岐点が高次分岐に寄りやすい。
- **ℓ_w=2.5 は弱すぎる。** ゲートなしに近く、動ける帯に側面出芽が入る。
- **a=0.06 ではゲート効果が弱い。** 先端がすでに安定（σ₂<0）で分岐が少ないため、凍結の効きどころが少ない。

最良ケースの詳細: [`results/phase_field_branching_3d_mobility_best.png`](results/phase_field_branching_3d_mobility_best.png)。数値は `results/phase_field_branching_3d_mobility_scan.json`。

回転 GIF（基本）: [`results/phase_field_branching_3d_a0_rotate.gif`](results/phase_field_branching_3d_a0_rotate.gif), [`results/phase_field_branching_3d_control_rotate.gif`](results/phase_field_branching_3d_control_rotate.gif)

回転 GIF（移動度ゲート）: [`a0.04_lw1.5`（最良）](results/phase_field_branching_3d_mobility_a0.04_lw1.5_rotate.gif), [`a0.04_nogate`](results/phase_field_branching_3d_mobility_a0.04_nogate_rotate.gif), [`a0.03_lw1.5`](results/phase_field_branching_3d_mobility_a0.03_lw1.5_rotate.gif), [`a0.03_nogate`](results/phase_field_branching_3d_mobility_a0.03_nogate_rotate.gif), [`a0.06_lw1.5`](results/phase_field_branching_3d_mobility_a0.06_lw1.5_rotate.gif), [`a0.06_nogate`](results/phase_field_branching_3d_mobility_a0.06_nogate_rotate.gif)

## 出力

`results/` に保存（生データ `results_raw/` は git 管理外）。

- `phase_field_branching_3d.py`: `phase_field_branching_3d_analysis.png`（シャープ界面解析）、`_benchmark.png`（`--bench` 時）、`_validation.png`、`_evolution.png`、`_morphology.png`、`_a0_rotate.gif`、`_control_rotate.gif`、`_summary.json`
- `phase_field_branching_3d_eps_scan.py`: `phase_field_branching_3d_eps_scan.png`、`_eps_scan.json`
- `phase_field_branching_3d_mobility.py`: `phase_field_branching_3d_mobility_scan.png`、`_mobility_metrics.png`、`_mobility_best.png`、`_mobility_scan.json`
- `_make_mobility_rotate_gifs.py`: `phase_field_branching_3d_mobility_{a0.03,a0.04,a0.06}_{nogate,lw1.5}_rotate.gif`（`results_raw/` の場を使用）

## 実行

```bash
cd python/1_continuous_scheme/1_1_diffusion_term/phase_field/phase_field_branching/3d
python3 phase_field_branching_3d.py
```

| コマンド例 | 意味 |
|------------|------|
| `python3 phase_field_branching_3d.py` | 解析＋ $a=0$ / $a=0.06$ の 3D 計算（256³、GPU: `torch_cuda`） |
| `python3 phase_field_branching_3d.py --bench` | 上に加えてバックエンド速度比較 |
| `python3 phase_field_branching_3d.py --quick` | 短縮版（128³、3000 ステップ） |
| `python3 phase_field_branching_3d.py --n 96 --steps 1500` | 動作確認 |
| `python3 phase_field_branching_3d.py --backend scipy32` | GPU なし |
| `python3 phase_field_branching_3d.py --a-control 0.06` | 対照計算の $a$（既定 0.06） |
| `python3 phase_field_branching_3d_eps_scan.py` | ε 走査（蛇行 vs 表面張力、約 20 分） |
| `python3 phase_field_branching_3d_mobility.py` | 移動度ゲート走査（約 25 分） |
| `python3 _make_mobility_rotate_gifs.py` | 移動度ケースの回転 GIF |

環境変数は読まない。
