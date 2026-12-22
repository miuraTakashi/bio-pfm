# Gray–Scott 1D（自己複製パルス）

**同梱スクリプト**: [`gray_scott_1d.py`](gray_scott_1d.py)

1D Gray–Scott の局在パルスが、西浦・上山の代表点で $1\to 2\to 4$ と段階的に分裂する様子を再現する。2D の Pearson 分類（α–μ）は [`gray_scott_2d`](../gray_scott_2d/gray_scott_2d.md) 側の対象である。

**Mathematica**: [`1.1.11.GrayScott.nb`](../../../../../Mathematica/1_continuous_scheme/1_1_diffusion_term/gray_scott/gray_scott_1d/1.1.11.GrayScott.nb)（題「パルスの分裂」）。

## モデルの導出（現象論）

**Gray–Scott** は触媒–基質型反応 $U+2V\to 3V$、$V\to P$ を 2 変量 RD で表す。

- **仮説**: $U,V$ の Fick 拡散。$U$ は一定速度の供給、$V$ は一次の除去。
- **保存則**: 各種の拡散＋反応源項。
- 1D では、局在パルスが分裂して山の数を増やす自己複製が標準的な対象になる。

## 支配方程式

基質 $u$、触媒 $v$ の 1 次元 Gray–Scott 系

$$
u_t = D_u u_{xx} - uv^2 + F(1-u),
$$

$$
v_t = D_v v_{xx} + uv^2 - (F+k)v.
$$

**境界条件**（Neumann・ゼロフラックス、上山 1999）:

$$
u_x(0,t)=u_x(L,t)=0,\qquad v_x(0,t)=v_x(L,t)=0.
$$

**初期条件**（中央の 1 山パルス。幅は格子点ではなく物理幅 $w=0.02$）:

$$
v(x,0) = 0.25\,\mathrm{sech}^2\bigl((x-L/2)/w\bigr),
$$

$$
u(x,0) = 1 - 0.5\,\mathrm{sech}^2\bigl((x-L/2)/w\bigr).
$$

遠方は一様状態 $(u,v)=(1,0)$。パルス核では $u$ が下がる（論文のスパイク型局在に合わせる）。

## 出典（原著・標準文献）

1D の数値・解釈の主文献は西浦・上山である。ノートも機構を `\cite{Nishiura:1999hk}`、遷移の常微分解釈を `\cite{Nishiura:2001 cr}` としている。

- **Nishiura, Y. & Ueyama, D.** (1999). A skeleton structure of self-replicating dynamics. *Physica D: Nonlinear Phenomena*, 130(1–2), 73–104. <https://doi.org/10.1016/S0167-2789(99)00010-X>  
  自己複製を、消滅した $n$ 山 Turing 枝のサドル・ノード（骨格）の余韻として捉える。
- **Ueyama, D.** (1999). Dynamics of self-replicating patterns in the one-dimensional Gray–Scott model. *Hokkaido Mathematical Journal*, 28(1), 175–210. <https://doi.org/10.14492/hokmj/1351001084>  
  1D・Neumann。代表例 $F=0.04$, $k=0.06075$, $D_u=2\times 10^{-5}$, $D_v=10^{-5}$（$L=0.5$, $N=500$ または $L=1.6$, $N=1500$）。$v$ の時空間図で $1\to 2\to 4$ 山へ分裂。
- **Nishiura, Y. & Ueyama, D.** (2001). Spatio-temporal chaos for the Gray–Scott model. *Physica D: Nonlinear Phenomena*, 150(3–4), 137–162. <https://doi.org/10.1016/S0167-2789(00)00214-1>  
  自己複製と自己崩壊の配置。$F=0.04$ では複製のあと安定 $n$ 山へ落ちる。時空カオスは例えば $F=0.035$, $k=0.05632$, $L=0.8$。
- **Ei, S.-I., Nishiura, Y. & Ueda, K.** (2001). $2^n$-splitting or edge-splitting? A manner of splitting in dissipative systems. *Japan Journal of Industrial and Applied Mathematics*, 18(2), 181–205. <https://doi.org/10.1007/BF03168570>
- **Nishiura, Y., Teramoto, T. & Ueda, K.** (2003). Scattering and separators in dissipative systems. *Physical Review E*, 67(5), 056210. <https://doi.org/10.1103/PhysRevE.67.056210>  
  進行パルスの正面衝突。$F=0.0198$, $D_u=5\times 10^{-5}$, $D_v=2.5\times 10^{-5}$, $L=2$, $\Delta x=0.005$。$k<k_c\approx 0.0497859$ で消滅、それ以上で反発。初期値は定着した進行パルスの対称対（Neumann 壁への衝突と等価）。
- **Yadome, M., Ueda, K. & Nagayama, M.** (2011). Chaotic motion of propagating pulses in the Gray–Scott model. *Physical Review E*, 83(5), 056207. <https://doi.org/10.1103/PhysRevE.83.056207>  
  $F=0.018$, $k=0.052$。停留パルス → 進行パルス → 進行 breather（時間周期の進行パルス）。触媒の拡散を 1、基質の拡散を $d$ とする。$d=4.088$ ではパルスの幅が振動し、$d\approx 1.898$ 付近では高さの振動からカオスへ周期倍化する。停留 breather 枝は相図にない。
- Pearson, J. E. (1993). Complex patterns in a simple system. *Science*, 261(5118), 189–192. <https://doi.org/10.1126/science.261.5118.189>  
  モデルの 2D カタログ（α–μ）。1D の分裂機構の主文献ではない。
- **Mathematica**: [`1.1.11.GrayScott.nb`](../../../../../Mathematica/1_continuous_scheme/1_1_diffusion_term/gray_scott/gray_scott_1d/1.1.11.GrayScott.nb)

## 数値計算スキーム

- **空間**: $x\in[0,L]$ の等間隔格子 $N$ 点、$\Delta x=L/(N-1)$。既定は上山 (1999) Fig. 3.1 の $L=0.5$, $N=500$（$\Delta x\approx 0.001$）。
- **拡散**: 2 階中心差分。端点は反射ゴースト（$u_{-1}=u_1$）による Neumann ラプラシアン $\partial_{xx}u|_0=2(u_1-u_0)/\Delta x^2$。
- **時間**: 陽的オイラー。$\Delta t=0.2\,\Delta x^2/D_u$（既定 $\approx 0.010$）。反応項は $O(F+k)$ で、この $\Delta t$ は拡散の安定条件 $D_u\Delta t/\Delta x^2\le 1/2$ より十分小さい。
- **記録**: $v(x,t)$ を約 400 枚のカイモグラフとして保存。時間は上向きが過去（`origin='upper'`、$t=0$ が図の上端）。
- **負荷**: 既定（$N=500$, $T=8000$）で約 $8\times 10^5$ 歩、数十秒。`--long` は $L=1.6$, $N=1500$（上山 Fig. 1.1）。

## パラメータ一覧

| 識別子 | 記号 | 既定値 | 単位 | 意味 |
|--------|------|--------|------|------|
| `F` (`NISHIURA_F`) | $F$ | 0.04 | — | 供給率（上山 1999 / 西浦・上山 1999） |
| `k` (`NISHIURA_K`) | $k$ | 0.06075 | — | 除去率（SN 列 $k_*\approx 0.0608$ のすぐ内側） |
| `du` (`NISHIURA_DU`) | $D_u$ | 2e-5 | — | 基質の拡散係数 |
| `dv` (`NISHIURA_DV`) | $D_v$ | 1e-5 | — | 触媒の拡散係数 |
| `L` | $L$ | 0.5 | — | 区間長（`--long` では 1.6） |
| `n` | $N$ | 500 | — | 格子点数（`--long` では 1500） |
| `t_end` (`NISHIURA_T`) | $T$ | 8000 | — | 積分時間 |
| `pulse_width` | $w$ | 0.02 | — | 初期パルスの物理半幅 |
| `n_kymo` | — | 400 | — | カイモグラフの時間枚数 |
| `cfl` | — | 0.2 | — | $\Delta t = \mathrm{cfl}\,\Delta x^2/D_u$ の係数 |

境界は周期ではなく Neumann。ノートの $k=0.0607$ は論文値 $0.06075$ に揃えた。

`--quick`（または環境変数 `GRAY_SCOTT_1D_QUICK=1`）では $N=160$, $T=400$（図の確認用。論文の長いプラトーは出ない）。

## 数理解析

西浦・上山の 1D 描像は次のとおり。自己複製は安定アトラクタではなく、折れた $n$ 山枝のサドル・ノードが $k$ 方向にほぼ整列したあとの遷移である（AHL: aftereffect of a hierarchy of saddle-node limiting points）。軌道は消えた 1 山・2 山にしばらく寄り、ジャンプして山を増やす。$F=0.04$ では最後に安定な高モードへ落ちる。$k_{\min}>k_{\mathrm{Hopf}}$（例: $F=0.035$）だと定数状態 $P=(1,0)$ が不安定なまま複製と崩壊がループし、時空カオスになる。

本計算は分岐図そのものは描かず、論文に数値例がある 1D レジームを時空間図として出す。

上山 (1999) Fig. 5.1 の 1D 相図は 4 領域である。(a) 定常パルス、(b) 振動パルス、(c) 自己複製（静的型は (a) の境界、伝播型は (b) の境界）、(d) その他（カオスを含む）。西浦・上山 (2001) Fig. 2.1 は同じ $D_u/D_v=2$ で領域を書き直し、**(b) は領域 2「進行パルス」**である。Neumann 区間では壁で反射するので、カイモグラフはジグザグになる。その場で幅・振幅だけが脈打つ停留 breather ではない。

Yadome–Ueda–Nagayama (2011) の分岐は停留パルス → 進行パルス → **進行** breather であり、停留 breather 枝は載っていない。彼らの変数は触媒 $u$（遠方 0、拡散 1）と基質 $v$（遠方 1、拡散 $d$）で、本コードの西浦変数（$u$ = 基質、$v$ = 触媒）では $D_u=d$, $D_v=1$ になる。$(d,F,k)=(4.088,0.018,0.052)$ では単一の進行パルスの**幅**が周期的に変わる。$d=1.9$（Arai–Kawamura）は小振幅の進行 breather で、カイモグラフ上は定常な進行パルスに近い。位相縮約の比較論文も、停留 breather の例に FHN、進行 breather の例に Gray–Scott を使う。1 山枝の Hopf（上山 Fig. 4.7、$L\approx 0.05$）は減衰振動か $(1,0)$ への崩壊で、安定な周期アトラクタの窓は見えない。偶関数部分空間に拘束すると領域 (b) のパルスは消滅する（進行は奇数モード）。半強結合の振幅 Hopf（Kolokolnikov–Ward–Wei）は $D_u/D_v\gg 1$ の別スケールで、閾値を超えるとスパイク崩壊になりやすい。

`--catalog` の 10 枚は次の論文点である。

| パネル | $F$ | $k$ | $L$ | 出典 |
|--------|-------|-------|-------|------|
| Standing pulse (a) | 0.04 | 0.0612 | 0.5 | 上山 1999 Fig. 5.1(a) 側 |
| Static SRP (c) | 0.04 | 0.06075 | 0.5 | 上山 1999 Fig. 3.1 |
| Faster static SRP | 0.04 | 0.0605 | 0.5 | 上山 1999 Fig. 3.7 |
| SRP, larger domain | 0.04 | 0.06075 | 0.8 | 上山 1999 Fig. 3.9 |
| Traveling pulse (b) | 0.025 | 0.0552 | 0.5 | 上山 1999 Fig. 5.1(b) / 西浦・上山 2001 領域 2 |
| Propagating SRP (c) | 0.025 | 0.0542 | 0.5 | 上山 1999 Fig. 5.2(b) |
| STC (static type) | 0.035 | 0.05632 | 0.8 | 西浦・上山 2001 |
| Traveling front (5) | 0.035 | 0.052 | 0.8 | 西浦・上山 2001 Fig. 6 領域 5 |
| Self-destruction | 0.04 | 0.0581 | 0.06 | 上山 1999 Fig. 4.9 |
| Decay to $(1,0)$ | 0.04 | 0.065 | 0.5 | 大きな $k$（単安定） |

旧 10 点を同じ Neumann・細格子で置くと、名前どおりの 2D パターンにはならず、実際は次の 3 種に落ちる。Soliton / Chaotic / Expanding / Slow replication → 反射する進行パルス。Traveling waves / Stripe formation / Pulse splitting → 静的自己複製。Branching / Mixed mode / Stable stripes → $(1,0)$ へ消滅。消滅型 STC（西浦・上山 2001 Fig. 2c）は本文に代表 $(F,k)$ が無いので未収録。

`--verify` のパネル 5 は上山 (b)＝進行パルス（壁反射）。パネル 6 は Yadome–上田–長山 (2011) の進行 breather。$(d,F,k)=(4.088,0.018,0.052)$、周期境界、$L=250$。西浦変数では $D_u=d=4.088$, $D_v=1$。対称な sech は左右の進行パルス対に割れるので、非対称な種から一方だけを残して定着させる。カイモグラフは幅が脈打つ 1 本の斜め線になる。$\Delta t=0.2\Delta x^2/D_u$ ではこのパルスが数値的に二つに割れるので、このパネルは $N=1600$、$\Delta t=0.12\Delta x^2/D_u$ とする。旧設定 $D_u=1$, $D_v=1.9$（拡散の対応が逆）と Neumann・対称種は、二つの進行パルスが壁で跳ねる V 字になっていた。$d=1.9$ は小振幅の進行 breather で、この格子では変調が小さくパルスが消えやすい。パネル 8 は上山 Fig. 5.2(b) の伝播型 SRP（$F=0.025$, $k=0.0542$, $L=0.5$, $N=500$）。相図 Fig. 5.1 と同じ 1 山初期値だが、完全に中央の偶関数 sech は 2 個の進行パルスの反射に閉じ、山が増えない。中心を $0.48L$ にずらすと、進行のあと $2\to 3$ で Turing 状態へ落ちる（振動枝 SN の余韻）。パネル 9 は静的 SRP と同じ $(F,k)=(0.04,0.06075)$ を $L=1.6$ で $T=14000$ まで積分した 1 山初期値で、$1\to 2\to 4\to 6$ となる。4 山のあと割れるのは両端だけで、内側の 2 山は停留する（栄・西浦・上田 2001 の edge-splitting）。パネル 12 は西浦・寺本・上田 (2003) の正面衝突消滅である。$F=0.0198$, $k=0.048<k_c\approx 0.0497859$, $D_u=5\times 10^{-5}$, $D_v=2.5\times 10^{-5}$, $L=2$。定着した進行パルスの対称対を初期値にする。旧条件 $k=0.0502$ は $k_c$ の反発側で、静止した対称 sech 対は中点（Neumann 壁と等価）で跳ね返っていた。

## 出力

| ファイル | 内容 |
|----------|------|
| [`results/gray_scott_1d.png`](results/gray_scott_1d.png) | $v(x,t)$。上山 (1999) Fig. 3.1（$L=0.5$, $N=500$） |
| [`results/gray_scott_1d_L1p6.png`](results/gray_scott_1d_L1p6.png) | 同上、`--long` のとき（$L=1.6$, $N=1500$） |
| [`results/gray_scott_1d_nishiura_catalog.png`](results/gray_scott_1d_nishiura_catalog.png) | 西浦・上山の 1D レジーム 10 枚（`--catalog`） |
| [`results/gray_scott_1d_old_sweep.png`](results/gray_scott_1d_old_sweep.png) | 旧 10 点 $(F,k)$ を論文の離散化で再計算（`--old-sweep`） |
| [`results/gray_scott_1d_pattern_verify.png`](results/gray_scott_1d_pattern_verify.png) | 文献 1D パターンの検証 15 枚（`--verify`） |

## 実行

```bash
cd python/1_continuous_scheme/1_1_diffusion_term/gray_scott/gray_scott_1d
python3 gray_scott_1d.py
python3 gray_scott_1d.py --long
python3 gray_scott_1d.py --catalog
python3 gray_scott_1d.py --old-sweep
python3 gray_scott_1d.py --verify
```

| オプション | 意味 |
|------------|------|
| （なし） | 既定の静的自己複製（$L=0.5$, $N=500$） |
| `--long` | 上山 Fig. 1.1（$L=1.6$, $N=1500$）も実行 |
| `--catalog` | 西浦・上山の 1D レジーム 10 枚 |
| `--old-sweep` | 旧 10 点 $(F,k)$ を論文の離散化で再計算 |
| `--verify` | 文献 1D パターンの検証グリッド |
| `--quick` | 短縮実行（$N=160$, $T=400$） |

| 環境変数 | 既定 | 意味 |
|----------|------|------|
| `GRAY_SCOTT_1D_QUICK` | 未設定 | `1` で `--quick` と同じ短縮実行 |


## 2D pattern stock
- x-t プロット15種類を100/15%
