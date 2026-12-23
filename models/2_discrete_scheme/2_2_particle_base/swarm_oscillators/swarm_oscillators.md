# 群れ振動子（2D、位相と位置の結合による集合パターン A–M）

> **原モデル**: Iwasa, Iida & Tanaka (2012)。このページはその再実装と解説です（文献は出典の節を参照）。

![swarm_oscillators の代表的な出力](figures/swarm_oscillators__c1-1__c2-1__field-particle_phase__case-phase-f.png)

対応スクリプト: [`swarm_oscillators.py`](swarm_oscillators.py)（本体）、[`parameter_sweep.py`](parameter_sweep.py)（$(c_1,c_2)$ スイープ用の補助スクリプト）。

Iwasa et al. (2012) の swarm oscillator モデルを 2 次元正方領域で積分し、相 A–M（凝集・格子・回転円・散乱など）の代表点を GIF で再現する。

## モデルの導出（現象論）

**群れ振動子** は、各粒子が内部位相 $\psi_i$ と位置 $\mathbf{r}_i$ を持ち、両者が結合して **同期＋空間パターン** を示す。

- **仮説**: 位相は Kuramoto 型の正弦結合で引き込み合い、位置は相手との位相差に応じて相手方向へ引き寄せ／反発する。
- **近似**: 粒子 $N$ 個の全結合で、結合強度は距離に対し指数減衰 $e^{-d}$。位相結合には距離比例の位相遅れ $\alpha d$ と位相シフト $c_1$（位相）、$c_2$（位置）を入れる。
- 次節の常微分方程式系はこの現象論をそのまま式にしたもの。

## 支配方程式

粒子 $i$ の位相 $\psi_i$、位置 $\mathbf{r}_i\in[0,L)^2$。距離 $d_{ij}=\|\mathbf{r}_j-\mathbf{r}_i\|$、重み $w_{ij}=e^{-d_{ij}}$（$w_{ii}=0$）:

$$
\frac{d\psi_i}{dt} = \sum_j w_{ij}\sin\bigl(\psi_j-\psi_i + \alpha d_{ij} - c_1\bigr),
$$

$$
\frac{d\mathbf{r}_i}{dt} = c_3 \sum_j w_{ij}\sin\bigl(\psi_j-\psi_i + \alpha d_{ij} - c_2\bigr)\thinspace\frac{\mathbf{r}_j-\mathbf{r}_i}{d_{ij}}.
$$

- **境界**: 位置は更新後に $\bmod L$ で領域内へ折り返すが、距離 $d_{ij}$ は **最小像規約を使わない通常のユークリッド距離**。したがって境界をまたぐ相互作用はなく、厳密な周期境界（トーラス）ではない。
- **初期条件**: $\psi_i\sim\mathrm{Uniform}(0,2\pi)$、$\mathbf{r}_i\sim\mathrm{Uniform}(0,L)^2$（`seed` 固定）。

## 出典（原著・標準文献）

- **論文再現バッチ（`main()`）**: Iwasa, M., Iida, K., & Tanaka, D. (2012). Various collective behavior in swarm oscillator model. *Physics Letters A*, 376(30–31), 2117–2121. <https://doi.org/10.1016/j.physleta.2012.05.025>  
  相 A–M の代表点 $(c_1,c_2)$、系サイズ $L=10$、粒子数 $N=50$、$c_3=\alpha=1$ は本文・Fig. 1–5 に合わせている。図表との対照用 PDF は手元の `References/swarm_oscillators/SwarmOscillatorsPatterns.pdf` に置いて参照（リポジトリには同梱しない）。
- 位相結合の原型: Kuramoto, Y. (1975). Self-entrainment of a population of coupled non-linear oscillators. In H. Araki (Ed.), *International Symposium on Mathematical Problems in Theoretical Physics* (Lecture Notes in Physics, Vol. 39, pp. 420–422). Springer. <https://doi.org/10.1007/BFb0013365>
- 自己駆動粒子の集団運動（離散モデル、関連文献）: Vicsek, T., Czirók, A., Ben-Jacob, E., Cohen, I., & Shochet, O. (1995). Novel type of phase transition in a system of self-driven particles. *Physical Review Letters*, 75(6), 1226–1229. <https://doi.org/10.1103/PhysRevLett.75.1226>（アトラス内: [`vicsek_model`](../vicsek_model/vicsek_model.md)）
- **Mathematica（移植元）**: `SwarmOscillators8.nb`（`simulate_swarm()` のシグネチャ既定はノート側の別パラメータセットに近い値のまま）。

## 数値計算スキーム

- **時間**: 陽的オイラー（$\Delta t=0.05$）。$\psi$ と $\mathbf{r}$ の右辺はどちらも更新前の位相差・距離から計算する（同時更新）。位相は $\bmod 2\pi$、位置は $\bmod L$。
- **相互作用**: $N\times N$ の距離行列をベクトル化して全対和を計算（$O(N^2)$／ステップ）。対角は距離 1・重み 0 にしてゼロ除算を回避。
- **計算負荷**: フル実行は 13 相 × 6000 ステップで数分程度。

## パラメータ一覧

### `main()` が呼ぶ論文再現（`generate_iwasa_et_al_phase_gifs` の既定）

| 識別子 | 記号 | 既定値 | 単位 | 意味 |
|--------|------|--------|------|------|
| `n` | $N$ | 50 | — | 振動子数 |
| `L` | $L$ | 10.0 | — | 領域一辺 |
| `c3` | $c_3$ | 1.0 | — | 位置更新のゲイン |
| `alpha` | $\alpha$ | 1.0 | — | 距離依存位相遅れ $\alpha d$ の係数 |
| `c1`, `c2` | $c_1, c_2$ | 相ごと（`IWASA_ET_AL_PHASES`、例: A は 5.5, 5.5） | — | 位相・位置結合の位相シフト（Fig. 1–5 の代表点） |
| `dt` | $\Delta t$ | 0.05 | — | 時間刻み |
| `n_steps` | — | 6000 | — | ステップ数 |
| `snapshot_interval` | — | 20 | — | スナップショット間隔 |
| `seed` | — | 42 | — | RNG シード |
| `fps`, `max_frames` | — | 16, 450 | — | GIF のフレームレート・最大フレーム数 |

### `simulate_swarm(...)` のキーワード既定（他スクリプトから単独で呼ぶ場合）

| 識別子 | 記号 | 既定値 | 単位 | 意味 |
|--------|------|--------|------|------|
| `n` | $N$ | 50 | — | 振動子数 |
| `L` | $L$ | 50.0 | — | 領域一辺 |
| `c1`, `c2` | $c_1, c_2$ | 1.5, 0.5 | — | 位相・位置結合の位相シフト |
| `c3` | $c_3$ | 2.0 | — | 位置更新のゲイン |
| `alpha` | $\alpha$ | 0.5 | — | 距離依存位相遅れの係数 |
| `dt` | $\Delta t$ | 0.05 | — | 時間刻み |
| `n_steps` | — | 5000 | — | ステップ数 |
| `snapshot_interval` | — | 1 | — | スナップショット間隔 |
| `seed` | — | 42 | — | RNG シード |

## 数理解析

- 位相同期の秩序変数 $R=|N^{-1}\sum_j e^{i\psi_j}|$ 等は本コードでは計算していない。**パターンの数値観察**が主。

## 出力

- `results/swarm_oscillators_phase_<A..M>.gif` — 相 A–M それぞれの時間発展（色 = 位相 $\psi$）。
- `results/swarm_oscillators_phases_A_M_grid.png` — 13 相の最終フレーム一覧。
- `parameter_sweep.py` の出力（git 管理外）: `parameter_sweep/swarm_oscillators_c1_<c1>_c2_<c2>.gif`（パターンのみの GIF）、`parameter_sweep_npz/swarm_oscillators_c1_<c1>_c2_<c2>.npz`（座標 `r`・位相 `psi` の時系列）。

## 実行

```bash
cd python/2_discrete_scheme/2_2_particle_base/swarm_oscillators
python3 swarm_oscillators.py
```

| 環境変数 | 既定 | 意味 |
|----------|------|------|
| `SWARM_OSCILLATORS_QUICK` | 未設定 | `1` で相 A のみ・800 ステップに短縮（`python/run_tests.sh` が設定） |

### パラメータスイープ（`parameter_sweep.py`）

$L=10$, $N=50$, $c_3=\alpha=1$ で $(c_1,c_2)$ を走査する。

```bash
cd python/2_discrete_scheme/2_2_particle_base/swarm_oscillators
python3 parameter_sweep.py              # 少数試行 4 点、1200 ステップ
python3 parameter_sweep.py grid005      # c1∈[1,6], c2∈[1,5] 刻み 0.05（8181 本、重い）→ GIF
python3 parameter_sweep.py grid005_npz  # 同グリッド → npz
```

| 環境変数 | 既定 | 意味 |
|----------|------|------|
| `SWARM_SWEEP_SKIP_EXISTING` | 未設定 | `1` で既存の GIF / npz をスキップ（再開用） |
| `SWARM_SWEEP_FULL` | 未設定 | `1` で引数なし実行時に旧 11×9 粗グリッド（6000 ステップ）を使う |


## 2D pattern stock
- A-Mの最終フレームを100/13％ずつ
