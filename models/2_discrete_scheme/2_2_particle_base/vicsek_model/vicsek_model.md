# Vicsek モデル（2D 自己駆動粒子、ノイズによる配向秩序–無秩序転移）

> **原モデル**: Vicsek et al. (1995)。このページはその再実装と解説です（文献は出典の節を参照）。

![vicsek_model の代表的な出力](figures/vicsek_model__eta-0p5__field-particle_heading__case-near-critical.png)

対応スクリプト: [`vicsek_model.py`](vicsek_model.py)。

周期境界の正方領域で、ノイズ幅 $\eta$ を変えた 4 レジームを同じ初期乱数で比較し、極秩序変数 $\Phi$ の時間発展を示す。

## モデルの導出（現象論）

**Vicsek モデル** は、自己推進粒子が **速度整列** で集団運動（collective motion）を示す。

- **仮説**: 各粒子は速さ $v_0$ 一定、方向は近傍平均方向＋ノイズ。
- **保存則**: 粒子数保存；運動量は一般に保存しない。
- 次節の離散更新が active matter の最小モデル。

## 離散モデル

粒子 $i$ の位置 $\mathbf{r}_i$、向き $\theta_i$ を周期境界上で更新:

$$
\theta_i(t+1)=\mathrm{Arg}\left(\sum_{j\in N_i} e^{i\theta_j(t)}\right)+\xi_i(t),\quad \xi_i\sim \mathrm{Uniform}[-\eta,\eta],
$$

$$
\mathbf{r}_i(t+1)=\mathbf{r}_i(t)+v_0\thinspace(\cos\theta_i,\sin\theta_i)\thinspace\Delta t.
$$

ここで $N_i$ は半径 $r_0$ 以内の近傍（自分自身を含む。距離は最小像規約で計算）。初期条件は位置・向きとも一様乱数（`seed` 固定）。

**ノイズ幅の定義に注意**: 原著 Vicsek et al. (1995) は $\xi_i\sim\mathrm{Uniform}[-\eta/2,\eta/2]$ を用いる。本実装は $[-\eta,\eta]$ なので、**本実装の $\eta$ は原著の $\eta/2$ に相当**する（原著の値と比較するときは本実装の $\eta$ を 2 倍する）。

## 出典（原著・標準文献）

- Vicsek, T., Czirók, A., Ben-Jacob, E., Cohen, I., & Shochet, O. (1995). Novel type of phase transition in a system of self-driven particles. *Physical Review Letters*, 75(6), 1226–1229. <https://doi.org/10.1103/PhysRevLett.75.1226>

### 公開実装との類似（コード出典の注記）

本スクリプトは Vicsek et al. (1995) の更新則のデモ用再実装であり、下記サイトのソースを転載したものではない。近傍平均＋角度ノイズという更新は公開ミニマル実装と近いが、本実装は全対全の最小像距離（`cKDTree` 不使用）である。

- Turci, F. *Minimal Vicsek model in Python*（`scipy.spatial.cKDTree` による近傍）: <https://francescoturci.wordpress.com/2020/06/19/minimal-vicsek-model-in-python/>

## 数値計算スキーム

- 時間: 離散時間の同時更新（Vicsek の更新則。ノイズ幅の定義のみ原著の 2 倍、上記注意参照）。向きを先に更新し、新しい向きで位置を進める。
- 近傍: $O(N^2)$ の全対全探索。変位は最小像 `(d + L/2) % L - L/2`（小規模デモ）。
- 境界: 位置は $\bmod L$ で周期的に折り返す。

## パラメータ一覧

`simulate_vicsek` の既定値。`main()` は `run_regimes` 経由で $\eta$ のみレジームごとに変え（下記「出力」）、`n_steps` は `VICSEK_QUICK` 時 300。

| 識別子 | 記号 | 既定値 | 単位 | 意味 |
|--------|------|--------|------|------|
| `n_particles` | $N$ | 300 | — | 粒子数（密度 $\rho=N/L^2=0.75$） |
| `L` | $L$ | 20.0 | — | 周期領域サイズ |
| `v0` | $v_0$ | 0.2 | — | 自己推進速度 |
| `r0` | $r_0$ | 1.0 | — | 配向近傍半径 |
| `eta` | $\eta$ | 0.5 | — | 角度ノイズ振幅（$\xi\sim\mathrm{Uniform}[-\eta,\eta]$、原著の $\eta/2$） |
| `dt` | $\Delta t$ | 1.0 | — | 時間刻み |
| `n_steps` | — | 600 | — | ステップ数 |
| `seed` | — | 42 | — | RNG シード |

## 出力

- `results/vicsek_model.png` — **ノイズ $\eta$ を変えた4レジーム比較**（同じ初期乱数・粒子数）
  - $\eta=0$: 秩序相（集団的に同じ向き、$\Phi\to 1$）
  - $\eta=0.5$: コード上のラベルは `near-critical`。ただし既定条件で $\Phi\approx 0.85$ と高秩序で、原著換算のノイズは $1.0$（密度 0.75）なので、原著 Fig. 2 の基準では **秩序相側** にあると考えられる（遷移点そのものではない）
  - $\eta=1.0$: 中間（部分秩序、600 ステップ時点で $\Phi\approx 0.3$）
  - $\eta=2.0$: 無秩序相（$\Phi$ が低いまま）
  - 上段: 最終配置（色＝向き $\theta$、矢印＝速度方向）
  - 下段: $\Phi(t)=|N^{-1}\sum_j e^{i\theta_j}|$
- `results/vicsek_model_ordered.gif` — $\eta=0$（秩序相）
- `results/vicsek_model_transition.gif` — $\eta=0.5$（ファイル名はコード上の slug `transition`）
- `results/vicsek_model_partial.gif` — $\eta=1.0$
- `results/vicsek_model_disordered.gif` — $\eta=2.0$
- `results/vicsek_model.gif` — `results/vicsek_model_ordered.gif` のコピー（後方互換）

## 実行

```bash
cd python/2_discrete_scheme/2_2_particle_base/vicsek_model
python3 vicsek_model.py
```

| 環境変数 | 既定 | 意味 |
|----------|------|------|
| `VICSEK_QUICK` | 未設定 | `1`/`true`/`yes` で 2 レジーム（$\eta=0,2$）、300 ステップに短縮 |

## 2D pattern stock
- 4種類を25%ずつ