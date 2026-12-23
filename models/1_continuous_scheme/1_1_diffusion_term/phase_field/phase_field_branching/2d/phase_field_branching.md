# phase_field_branching — 2D 分枝形態形成フェーズフィールド（2 場、円形シードからの枝分かれ成長）

> **原モデル**: Kobayashi (1993)。このページはその再実装と解説です（文献は出典の節を参照）。

対応スクリプト: [`phase_field_branching.py`](phase_field_branching.py)。3D 版（球＋摂動、皺／枝の予測と検証、GPU 高速化）は [`../3d/phase_field_branching_3d.md`](../3d/phase_field_branching_3d.md)。

## モデルの導出（現象論）

枝分かれ成長は **界面の曲率** と **物質供給** の競合で説明される。

- **仮説 1（組織の形状）**: 組織（$u\approx1$）と外部（$u\approx0$）を 1 本のフェーズフィールド $u$ で表す。$u$ は界面エネルギー（勾配＋二重井戸）を下げる方向に **非保存的**（Allen–Cahn 型）に緩和し、拡散係数 $d_u=\varepsilon^2 d$ の小さな拡散と 3 次の反応項 $u(1-u)(u-\tfrac12)$ を持つ。これにより界面は幅 $O(\varepsilon)$ の遷移層となり、曲率を減らす（形を丸める）方向に動く。$u$ の総量は保存しない（フラックス $J=-M\nabla\mu$ による保存則は使わない）。
- **仮説 2（成長を促す拡散シグナル）**: 第 2 の場 $v$ は、組織の外で供給され（湧き出し $1$）、組織の存在で抑えられ（$-u$）、線形に減衰する（$-v$）シグナル（栄養・成長因子に相当）である。$v$ は $u$ より速く拡散し（$d_v=d\gg d_u$）、定常的には $v\approx 1-u$ を空間的にぼかした分布になる。
- **仮説 3（結合）**: $v$ は $u$ の双安定の閾値をずらす駆動 $v-\tfrac12$ として入る（反応項 $u(1-u)(u+v-1)$）。$v\gt\tfrac12$ の場所では界面が外へ進み、$v\lt\tfrac12$ では退く。
- **分枝の機構**: 外へ突き出た部分は周囲の外部から $v$ を受け取りやすく $v$ が高いので、さらに伸びる。凹んだ部分は $v$ が低く遅れる。この正のフィードバック（Mullins–Sekerka 型の拡散律速不安定）が界面の曲率による安定化と競合し、有限波長で平面界面が不安定化して分枝が生じる（「数理解析」の線形安定性を参照）。
- 次節はこれらの仮説を式にした 2 場の反応拡散系の時間離散形。

## 支配方程式

連続的には 2 場 $u,v$ の反応–拡散型。コードは各ステップで（半離散化の 1 ステップ）

$$
f = u + \Delta t\thinspace u(1-u)\bigl(u-\tfrac12 + (v-\tfrac12)\bigr),
$$

$$
g = v + \Delta t\thinspace(1-u-v),
$$

$$
u^{n+1} = \mathcal{F}^{-1}\bigl[k_u \thinspace\mathcal{F}(f)\bigr],\quad
v^{n+1} = \mathcal{F}^{-1}\bigl[k_v \thinspace\mathcal{F}(g)\bigr].
$$

ここで $\mathcal{F}$ は 2D 実 FFT（`rfft2`）、$k_u,k_v$ は拡散を陰的に処理する周波数空間の乗数。拡散係数は $d_u=\varepsilon^2 d$, $d_v=d$。

境界は周期。初期条件は中心円（格子単位の半径 $1/\Delta x$ に格子点ごとの一様乱数 $U(-1,1)$ を加えたしきい値の内側）で $u=1$、$v=0$（Mathematica ノート準拠）。

## 出典（原著・標準文献）

分枝・デンドライト成長をフェーズフィールド＋拡散場（秩序変数と補助場）で扱う系として、**Kobayashi の Physica D 論文**が最も広く参照される古典である。

- **Kobayashi, R.** “Modeling and numerical simulations of dendritic crystal growth.” *Physica D* **63**, 410–423 (1993). <https://doi.org/10.1016/0167-2789(93)90120-P>  
  キネティック項・異方性を含むフェーズフィールド方程式と熱（拡散）場の結合によるデンドライト分枝の数値デモの出発点。
- **Karma, A. & Rappel, W.-J.** “Quantitative phase-field modeling of dendritic growth in two and three dimensions.” *Physical Review E* **57**, 4323–4349 (1998). <https://doi.org/10.1103/PhysRevE.57.4323>  
  Kobayashi 系を踏まえた**薄界面極限との整合**を重視した定量フェーズフィールドモデリング（分枝・先端速度などの精密化）。
- **Murray, J. D.** *Mathematical Biology II: Spatial Models and Biomedical Applications*（3rd ed., Springer, 2003）. <https://doi.org/10.1007/b98869> — 反応拡散・パターン形成の応用数学の文脈。

本コードの具体的な $f,g$（および Mathematica ノート由来の離散式）は **アトラス用デモ**であり、上記の凝固フェーズフィールドと式を 1 対 1 で同一視するものではないが、**秩序場 $u$ と遅い拡散場 $v$ の 2 場構造＋界面近傍の不安定化**という読み方では Kobayashi 系の系譜に位置づけられる。

## 数値計算スキーム

- **空間**: 周期格子（$200\times200$）、5 点ラプラシアンの陰的拡散カーネルを `rfft2`（`norm="ortho"`）で反転（ノートの `ku = 1/Fourier[kernelU]/gridSize`）。
- **時間**: 反応陽式＋拡散陰式（半陰式）。$n_{\mathrm{steps}}/4$ ごとにスナップショットを保存（初期を含め 5 枚）。

## パラメータ一覧

`simulate_phase_field_branching` の既定値（`main()` は `n_steps=6000` を明示して呼ぶ）。

| 識別子 | 記号 | 既定値 | 単位 | 意味 |
|--------|------|--------|------|------|
| `domain_size` | $L$ | 20.0 | — | 領域一辺の長さ |
| `dx` | $\Delta x$ | 0.1 | — | 空間刻み |
| `eps` | $\varepsilon$ | 0.2 | — | 界面幅 |
| `d` | $d$ | 0.1 | — | 拡散スケール（$d_v=d$, $d_u=\varepsilon^2 d$） |
| `dt` | $\Delta t$ | 0.5 | — | 時間刻み |
| `n_steps` | — | 6000 | — | ステップ数 |
| `seed` | — | 42 | — | 初期ノイズ用 RNG シード |

## 数理解析

- 2D パターン自体の厳密解は扱わないが、**平面界面のシャープ界面極限まわりの線形安定性**は
  [`phase_field_branching.py`](phase_field_branching.py) 内で数値的に実施している。
  1D 定常界面を Newton 法で求め、摂動 $\propto e^{\lambda t + i k y}$ の固有値 $\lambda$ から
  $\max_k \mathrm{Re}\thinspace\lambda(k)$ を評価。既定パラメータでは **有限の横波数 $k$ で
  $\mathrm{Re}\thinspace\lambda \gt 0$** となり、平面界面は線形不安定（分枝が起こりうることと整合）。
  `main()` 実行時に `results/phase_field_branching_linear_stability.png` を出力。

## phase_field_standard_model 形式との対応（u 方程式）

`u` の更新は、以下の対応で `phase_field_standard_model` 形式
$$
\frac{\partial u}{\partial t}
= \frac{c_0^2}{\tau}\Delta u
+ \frac{1}{\epsilon^2\tau}u(1-u)\left(u-\frac12+\frac{\epsilon}{\sqrt2\thinspace c_0}F\right)
$$
に読み替え可能（数値的に同値）。

### 対応式

$$
\epsilon=\mathrm{eps},\quad
\tau=\frac{1}{\mathrm{eps}^2},\quad
c_0=\sqrt{d},\quad
F(v)=\frac{\sqrt{2}\thinspace c_0}{\epsilon}\left(v-\frac12\right)
$$

このとき
$$
\frac{c_0^2}{\tau}=\mathrm{eps}^2 d,\quad
\frac{1}{\epsilon^2\tau}=1,\quad
\frac{\epsilon}{\sqrt2 c_0}F(v)=v-\frac12
$$
となるため、元の反応項
$$
u(1-u)\left(u-\frac12+(v-\frac12)\right)
$$
と厳密に一致する。

注意: これは **u 方程式の同値変形**であり、モデル全体は `v` の時間発展式
$$
\frac{\partial v}{\partial t}=d\thinspace\Delta v+(1-u-v)
$$
を含む 2 場系である。

## 出力

- `results/phase_field_branching.png` — $u$（上段）と $v$（下段）のスナップショット（step 0, 1500, 3000, 4500, 6000）。
- `results/phase_field_branching_interface_width.png` — 最終 $u$ の二値マスク・距離マップ・スケルトンと局所の太さ分布（非対称ストライプ解の予測幅、tanh フィット幅との比較）。
- `results/phase_field_branching_linear_stability.png` — 平面界面のシャープ界面線形安定性 $\mathrm{Re}\thinspace\lambda(k)$。

## 実行

```bash
cd python/1_continuous_scheme/1_1_diffusion_term/phase_field/phase_field_branching/2d
python3 phase_field_branching.py
```

コマンドライン引数・環境変数はない。

## 2D pattern stock
- 異なるシードでstep 3000の画像を100%
