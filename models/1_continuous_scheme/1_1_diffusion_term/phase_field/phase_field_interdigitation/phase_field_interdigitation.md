# phase_field_interdigitation — 2D 頭蓋縫合の入り組み（interdigitation）フェーズフィールド（2 場、標準 Allen–Cahn 形）

> **原モデル**: Miura et al. (2009); Yoshimura et al. (2016)。このページはその再実装と解説です（文献は出典の節を参照）。

![phase_field_interdigitation の代表的な出力](figures/phase_field_interdigitation__sigma-0p0045__dv-0p1__v_star-0p44__field-u__case-interdigitating-interface.png)

対応スクリプト: [`phase_field_interdigitation.py`](phase_field_interdigitation.py)。アトラスの Mathematica ノート `Mathematica/1_continuous_scheme/1_1_diffusion_term/phase_field/phase_field_interdigitation/1.1.8.SuturePhaseField13.nb` からの移植。

周期境界の 2D 領域で、中央の帯状ギャップ（縫合、$u=0$）を骨（$u=1$）が挟む初期配置から、骨前線が蛇行して入り組む過程を計算し、平坦バンドの線形安定性と比較する。

## モデルの導出（現象論）

頭蓋縫合では、2 枚の骨の間に未分化な縫合組織の隙間が保たれたまま、骨の縁が指状に入り組む（interdigitation）。

- **骨と縫合組織**: 骨（$u\approx1$）と縫合組織（$u\approx0$）を 1 本のフェーズフィールド $u$ で表す。骨前線は幅の有限な界面で、Allen–Cahn 型の非保存緩和により曲率を減らす（平らにする）方向に動く。
- **骨形成シグナル**: 縫合組織（$1-u$）で生成され、一様に減衰し、拡散する場 $v$ を置く。$v$ が臨界値 $v_{\ast}$ を超える場所では骨前線が縫合側へ進み、下回ると退く（駆動 $F(v)=g\thinspace(v-v_{\ast})$）。
- **隙間の維持**: 骨が縫合に入り込むと生成源（$1-u$）が減って $v$ が下がるので、前線は止まり、一定幅の隙間が残る。
- **入り組み**: 縫合側へ突き出た骨の先端は周囲の縫合組織から $v$ を受け取りやすく、さらに進む。この拡散を介した不安定化と界面の曲率による安定化（$\sigma$）が競合し、前線が蛇行して入り組む（「数理解析」）。
- これらを式にしたのが次節の 2 場系である。

## 支配方程式

**u** は `phase_field_standard_model` と同一の Allen–Cahn 標準形。**v** は拡散するシグナル場（interdigitation 固有）。

$$
\frac{\partial u}{\partial t}
= \frac{c_0^2}{\tau}\Delta u
+ \frac{1}{\epsilon^2\tau}\thinspace u(1-u)\Bigl(u-\tfrac12 + \frac{\epsilon}{\sqrt{2}\thinspace c_0}\thinspace F(v)\Bigr),
$$

$$
\frac{\partial v}{\partial t} = (1-u) - v + d_v \Delta v.
$$

### 駆動項と旧 Mathematica 記法との対応

旧ノートブック形:

$$
\frac{\partial u}{\partial t} = u(1-u)\Bigl(u-\tfrac12 - \tfrac{0.1(0.44-v)}{\sqrt{2\sigma}}\Bigr) + \sigma\thinspace\Delta u
$$

| 記号 | 意味 | 既定値（デモ） |
|------|------|----------------|
| $\sigma$ | **物理量**: $u$ の拡散係数 $d_u=c_0^2/\tau$ | 0.0045 |
| $c_0$ | 速度スケール（$\tau=1$ のとき $c_0=\sqrt\sigma$） | $\sqrt\sigma\approx0.0671$ |
| $\tau$ | 時間スケール（フリーパラメータ） | 1.0 |
| $v_{\ast}$ | 臨界濃度 | 0.44 |
| $F(v)$ | 標準駆動 | $0.1\thinspace(v-v_{\ast})$ |

**物理式（数値計算・線形安定性で使用）**:

$$
\frac{\partial u}{\partial t}
= \sigma\thinspace\Delta u
+ u(1-u)\Bigl(u-\tfrac12 + \frac{0.1\thinspace(v-v_{\ast})}{\sqrt{2\sigma}}\Bigr)
$$

**ε について**: 上の Allen–Cahn 標準形への書き換えでは ε は記法上のフリーパラメータ。本実装は物理式を直接積分するため **ε は安定性にも時間発展にも入らない**（標準形で ε=1, τ=1, c₀=√σ と同値）。

検算: `beta = ε/(√2 c0) = 1/(√2 √σ)` かつ `F = 0.1(v-v*)` より
`beta·F = 0.1(v-v*)/√(2σ)` → 旧反応項と一致。

## phase_field_standard_model との関係

- **u 方程式**: `phase_field_standard_model.py` と同じ形の反応項 `_allen_cahn_reaction` を使用。
- **違い**: 本モデルでは駆動 `F` が **v に依存**（骨形成シグナル結合）。v 方程式は standard_model には無い追加場。
- **数値スキーム**: 反応項陽的 + `fftfreq` 半陰式拡散（standard_model と同型）。

## 出典（原著・標準文献）

### 頭蓋縫合の interdigitation（三浦ら）

- Miura, T., Perlyn, C. A., Kinboshi, M., Ogihara, N., Kobayashi-Miura, M., Morriss-Kay, G. M., & Shiota, K. (2009). Mechanism of skull suture maintenance and interdigitation. *Journal of Anatomy* **215**(6), 642–655. <https://doi.org/10.1111/j.1469-7580.2009.01148.x>
- Yoshimura, K., Kobayashi, R., Ohmura, T., Kajimoto, Y., & Miura, T. (2016). A new mathematical model for pattern formation by cranial sutures. *Journal of Theoretical Biology* **408**, 66–74. <https://doi.org/10.1016/j.jtbi.2016.08.003>
- Shibusawa, N., Endo, Y., Morimoto, N., Takahashi, I., & Miura, T. (2021). Mathematical modeling of palatal suture pattern formation: morphological differences between sagittal and palatal sutures. *Scientific Reports* **11**, 8995. <https://doi.org/10.1038/s41598-021-88255-y>
- **三浦岳**『発生の数理』第 9 章、京都大学学術出版会、2015 年。ISBN 978-4-87698-887-7。<https://www.kyoto-up.or.jp/books/9784876988877.html>

### 界面の数学（一般）

- Cahn, J. W., & Hilliard, J. E. (1958). Free energy of a nonuniform system. I. Interfacial free energy. *Journal of Chemical Physics* **28**(2), 258–267. <https://doi.org/10.1063/1.1744102>
- Allen, S. M., & Cahn, J. W. (1979). A microscopic theory for antiphase boundary motion and its application to antiphase domain coarsening. *Acta Metallurgica* **27**(6), 1085–1095. <https://doi.org/10.1016/0001-6160(79)90196-2>

## 数値計算スキーム

- **空間**: 周期境界、`fftfreq` スペクトル法（`fft2` / `ifft2`）。
- **時間**: 反応項を陽的に足し込み後、拡散を周波数空間で除算（半陰式）。
- **次元**: 2D 本計算 + 1D 線形安定性解析（平坦中央バンド）。
- **初期条件（2D）**: $u=1$ の中に、中心行から $1/\Delta x$ 格子（物理長 1）に格子点ごとの一様乱数 $U(-1,1)$ を加えた半幅の帯で $u=0$。$v=0$。2D の初期帯半幅は `--band-half-width` によらず固定（`--band-half-width` は線形安定性解析の基準解にのみ使う）。
- `--verify-one-step` で旧カーネル版と `fftfreq` 版の 1 ステップ更新を比較できる。

## パラメータ一覧

| 識別子 | 記号 | 既定値 | 単位 | 意味 |
|--------|------|--------|------|------|
| `DEFAULT_SIGMA` | $\sigma$ | 0.0045 | — | **物理量**: $u$ の拡散係数（sharp-interface 極限は $\sigma\to0$） |
| `DEFAULT_C0` | $c_0$ | $\sqrt{0.0045}\approx0.0671$ | — | 速度スケール（$d_u=c_0^2/\tau$） |
| `DEFAULT_TAU` | $\tau$ | 1.0 | — | 時間スケール |
| `DEFAULT_DV` | $d_v$ | 0.1 | — | $v$ の拡散係数 |
| `DEFAULT_V_STAR` | $v_{\ast}$ | 0.44 | — | 臨界濃度 |
| `DEFAULT_FORCING_GAIN` | $g$ | 0.1 | — | 駆動ゲイン（$F(v)=g\thinspace(v-v_{\ast})$） |
| `DEFAULT_DOMAIN_SIZE` | $L$ | 10.0 | — | 領域一辺 |
| `DEFAULT_BAND_HALF_WIDTH` | $w$ | 1.0 | — | 線形安定性の基準バンド半幅（ギャップ幅 $2w=2$） |
| `DEFAULT_DX`, `DEFAULT_DY` | $\Delta x, \Delta y$ | 0.1, 0.1 | — | 空間刻み |
| `DEFAULT_DT` | $\Delta t$ | 0.5 | — | 時間刻み |
| `DEFAULT_TOTAL_STEPS` | — | 10000 | — | 総ステップ |
| `DEFAULT_SEED` | — | 42 | — | 2D 初期帯ノイズ用 RNG シード |
| `--sigmas` | — | 0.0045, 0.003, 0.002, 0.001（quick: 0.0045, 0.002） | — | 線形安定性の $\sigma$ スイープ |

## 数理解析

### 平坦中央バンド（既定）

2D 計算と同型の **1D 断面（y 方向）** を基準に、バンドに沿った方向（x）の摂動 $\delta u,\delta v \propto e^{\lambda t + ikx}$ の線形安定性を評価する。

- **基準解**: 領域 $L=10$ 上の平坦中央バンド（$|y-L/2|\lt w$ で $u=0$、それ以外 $u=1$、$w=1$ → ギャップ幅 2）
- **定常連成**: `pseudotime_relax_band_1d` で $(u_0,v_0)$ に半陰式擬似時間緩和
- **in-phase 摂動**: $y=L/2$ に関する鏡映偶モードの $\max_k \mathrm{Re}\thinspace\lambda(k)$
- **2D との対応**: 解析の $k$ は 2D の **界面蛇行方向（x）** の波数に対応
- **sharp-interface 極限**: 物理拡散 $\sigma\to0$ で in-phase 枝が不安定化しうる

### 線形安定性 PNG の読み方

- 平坦バンド定常解近傍の **in-phase 分岐** の線形成長率（横軸 $k$ はバンドに沿った x 方向）。
- $\max_k \mathrm{Re}\thinspace\lambda(k) \gt 0$ なら、その $k^{\ast}$ から最不安定波長 $2\pi/k^{\ast}$ を読み取れる。
- $\max_k \mathrm{Re}\thinspace\lambda(k) \lt 0$ でも、2D 非線形過渡・有限振幅・ノイズ付き初期条件では模様が現れうる。

### 安定性解析手順（バンド、再現メモ）

1. `_build_band_initial_1d` で平坦バンド初期条件を設定。
2. `pseudotime_relax_band_1d` で定常 $(u_0,v_0)$ に緩和。
3. `_reflection_perm_center` により $y=L/2$ 偶対称 in-phase モードを抽出。
4. `dispersion_inphase_branch` で $k$ 掃引し PNG を出力。

### 参考: 最適ラメラ解析（`--lamella-stability`）

旧実装の 1D 周期ラメラ（骨幅 $W$、ギャップ $G$）に対する in-phase 安定性。2D バンド計算とは幾何が異なる。

1. `optimal_lamella_widths_v_balance` で $(W,G)$ を求める。
2. `pseudotime_relax_periodic_1d` で定常化。
3. ギャップ中点に関する in-phase 摂動を評価。

## 出力

`results/`（`--output-dir` 指定時はその下の `results/`）:

| ファイル | 内容 |
|----------|------|
| `phase_field_interdigitation_2d_u.gif` | 2D 時間発展（$u$） |
| `phase_field_interdigitation_2d_v.gif` | 2D 時間発展（$v$） |
| `phase_field_interdigitation_final_frame.png` | 最終フレームの $u$, $v$ 空間分布 |
| `phase_field_interdigitation_uv_scatter.png` | 最終フレームの $(u,v)$ 散布図と、直前の保存フレームからの変化ベクトル |
| `phase_field_interdigitation_delta_u.png` | 同じ 2 フレーム間の $\Delta u$ の空間分布 |
| `PhaseFieldInterdigitation_linear_stability.png` | 1D 線形安定性（平坦中央バンド、in-phase 枝） |

線形安定性 PNG は旧名のまま（同フォルダに古い `phase_field_interdigitation_linear_stability.png` と `phase_field_interdigitation.png` が残っており、現行コードはこれらを生成しない）。

## 実行

```bash
cd python/1_continuous_scheme/1_1_diffusion_term/phase_field/phase_field_interdigitation
python3 phase_field_interdigitation.py
```

| オプション | 意味 |
|------------|------|
| `--sigma` | 物理拡散 $\sigma$（$c_0=\sqrt\sigma$, $\tau=1$ に設定） |
| `--c0`, `--tau` | 標準形のスケール（既定 $c_0=\sqrt{0.0045}$, $\tau=1$） |
| `--dv`, `--dx`, `--dy`, `--dt`, `--n-steps`, `--seed` | 上表のパラメータ |
| `--domain-size` | 領域長 $L$（既定 10） |
| `--band-half-width` | 線形安定性のバンド半幅 $w$（既定 1、ギャップ幅 $2w$） |
| `--lamella-stability` | 旧来の最適ラメラ解析（参考用） |
| `--linear-stability-only` | 2D をスキップし線形安定性 PNG のみ |
| `--sigma-sweep`, `--sigmas`, `--sigma-sweep-quick` | 線形安定性で $\sigma$ スイープ（sharp-interface 極限 $\sigma\to0$） |
| `--uv-scatter-only` / `--final-frame-only` / `--delta-u-only` | 2D 計算後、該当 PNG のみ出力 |
| `--verify-one-step` | 旧カーネル版と `fftfreq` 版の 1 ステップ比較のみ |
| `--output-dir` | 出力先 |

例:

```bash
python3 phase_field_interdigitation.py --linear-stability-only --sigma-sweep
python3 phase_field_interdigitation.py --lamella-stability --linear-stability-only
```

環境変数は読まない。
