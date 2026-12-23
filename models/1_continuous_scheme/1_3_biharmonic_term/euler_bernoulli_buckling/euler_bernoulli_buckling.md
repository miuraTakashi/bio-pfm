# Euler–Bernoulli 梁 1D（軸圧縮・成長による座屈と再編成、4 段）

> **原モデル**: Euler–Bernoulli beam theory; morphoelastic rods after Goldstein & Goriely (2006)。このページはその再実装と解説です（文献は出典の節を参照）。

![euler_bernoulli_buckling の代表的な出力](figures/euler_bernoulli_buckling_hierarchy.png)

対応スクリプト: [`euler_bernoulli_buckling.py`](euler_bernoulli_buckling.py)。

学部生向けの丁寧な導出・線形解析・図の読み方は LaTeX ノート
[`euler_bernoulli_buckling_notes.tex`](euler_bernoulli_buckling_notes.tex)
（PDF: `euler_bernoulli_buckling_notes.pdf`）を参照
（LuaLaTeX: `lualatex euler_bernoulli_buckling_notes.tex` を 2 回。Overleaf でも可）。

フォルダ構成: 実装・要約・ノートは直下、計算図は `results/`。根拠論文 PDF はリポジトリルートの `References/euler_bernoulli_buckling/`（git 管理外）。

周期境界・FFT 半陰式。各段は前段に 1 項だけ足す。

1. 瞬間荷重の線形 Euler–Bernoulli（$k_s=0$、$h_0=0$、$P=P_0$）
2. Winkler 基盤 $k_s$
3. 成長 $\Delta L=\nu t$ と、曲線長による $P$ の飽和
4. 無負荷形状 $h_0$ が $h$ に近づく再編成（morphoelastic remodeling）。金属の降伏塑性ではない。$t_{\mathrm{release}}$ 以降は $P=0$

## モデルの導出（現象論）

- **現象**: 軸圧縮で横変位 $h(x,t)$ が座屈する。成長で余長が増えると、たわみがその長さを吸収して圧縮が頭打ちになる。荷重を外せば、弾性なら平坦に戻り、$h_0$ が追いついていれば座屈形状が残る。
- **仮説**: 曲率剛性は無負荷形状との差 $h-h_0$ に働き、一様な Winkler 基盤も同じ差を戻す。圧縮 $P>0$ は現在のたわみ $h$ を増幅する。
- **近似**: 1D、周期境界、オーバーダンプ $\mu\partial_t h$。曲率は小傾きの $\partial_{xx}$。曲線長だけは $\int\sqrt{1+h_x^2}\thinspace dx$ を使う。

## 支配方程式

圧縮を正とする。周期境界。投影長 $L$ は固定。段 1–3 では $h_0=0$。

### 段 1. 瞬間荷重の線形 Euler–Bernoulli

$k_s=0$、$h_0=0$。荷重は一定。

$$
\mu \frac{\partial h}{\partial t}
= -P_0 \frac{\partial^2 h}{\partial x^2}
- EI \frac{\partial^4 h}{\partial x^4}.
$$

$$
P(t)=P_0.
$$

線形なので、振幅は指数関数的に増え、有限の座屈形状には止まらない。

### 段 2. Winkler 基盤

段 1 に $-k_s h$ を足す。荷重は同じ $P_0$。

$$
\mu \frac{\partial h}{\partial t}
= -P_0 \frac{\partial^2 h}{\partial x^2}
- EI \frac{\partial^4 h}{\partial x^4}
- k_s h.
$$

$$
P(t)=P_0.
$$

一様な $k_s$ は全モードの成長率から $k_s/\mu$ を引く。ステップ荷重で最も速く成長する波数 $k^2=P_0/(2EI)$ は段 1 と同じである。onset の臨界波数は $k_{\ast}=(k_s/EI)^{1/4}$、最小座屈荷重は $P_c=2\sqrt{EI\thinspace k_s}$。この $k_{\ast}$ がパターンを決めるのは、荷重が $P_c$ をゆっくり通過する段 3 である。

### 段 3. 成長と、曲線長による $P$ の飽和

段 2 の一定荷重を、成長で増える余長と曲線長の差に置き換える。$h_0=0$。

$$
\mu \frac{\partial h}{\partial t}
= -P(t) \frac{\partial^2 h}{\partial x^2}
- EI \frac{\partial^4 h}{\partial x^4}
- k_s h.
$$

$$
\Delta L(t)=\nu t.
$$

$$
L_{\mathrm{arc}}=\int_0^L \sqrt{1+h_x^2}\thinspace dx.
$$

$$
P(t)=\frac{ES}{L}\bigl(\Delta L(t)-(L_{\mathrm{arc}}-L)\bigr).
$$

傾きが小さい極限では $L_{\mathrm{arc}}-L \approx \tfrac12\int_0^L h_x^2\thinspace dx$。$L_{\mathrm{arc}}-L$ が $\Delta L$ に追いつくと $P$ は下がる。$\bar P(t)=ES\Delta L/L$ は、たわみが無いときの荷重である。

### 段 4. 無負荷形状の再編成

段 3 に、$h_0$ が $h$ へ寄る式を足す。曲げと基盤は差 $h-h_0$ に働く。金属の降伏塑性ではない。

$$
\mu \frac{\partial h}{\partial t}
= -P(t) \frac{\partial^2 h}{\partial x^2}
- EI \frac{\partial^4 (h-h_0)}{\partial x^4}
- k_s (h-h_0).
$$

$$
\frac{\partial h_0}{\partial t}=\frac{1}{\tau_p}(h-h_0).
$$

軸力の基準長さは投影長 $L$ ではなく、無負荷形状の曲線長である。$h_0=0$ のとき $L_0=L$ となり、段 3 の $P$ に戻る。

$$
L_0=\int_0^L \sqrt{1+(\partial_x h_0)^2}\thinspace dx,\qquad
L_{\mathrm{arc}}(h)=\int_0^L \sqrt{1+h_x^2}\thinspace dx.
$$

$$
\Delta L(t)=\nu t.
$$

$t \lt t_{\mathrm{release}}$ では

$$
P(t)=\frac{ES}{L_0}\bigl(\Delta L(t)-(L_{\mathrm{arc}}(h)-L_0)\bigr).
$$

$t \ge t_{\mathrm{release}}$ では

$$
P(t)=0.
$$

除荷の平衡は $h=h_0$ なので、追いついた座屈が残る。小傾きでは固有曲率 $\kappa_0\approx\partial_{xx}h_0$ が $\kappa\approx\partial_{xx}h$ へ緩和する。弾性ひずみを $e=h-h_0$ とおくと $\partial_t e=\partial_t h-e/\tau_p$ で、曲げ・基盤は $e$ に比例し、$e$ は Maxwell 型に減衰する。

図に重ねる弾性の対照は、上の $h$ の式で $h_0=0$ に固定し（$\tau_p=\infty$）、同じ $t_{\mathrm{release}}$ で $P=0$ にしたものである。除荷後は平坦へ戻る。

半陰式（$P^n$ と $h_0^n$ は陽、$h^{n+1}$ は陰）は [`euler_bernoulli_buckling.py`](euler_bernoulli_buckling.py) を参照。$h_0=0$ のとき従来のモード更新に一致する。

## 出典（原著・標準文献）

- Abramian, A. K., Vakulenko, S. A., van Horssen, W. T., & Lukichev, D. V. (2021). Dynamics and buckling loads for a vibrating damped Euler–Bernoulli beam connected to an inhomogeneous foundation. *Archive of Applied Mechanics*, 91(4), 1291–1308. <https://doi.org/10.1007/s00419-020-01823-y>
- Goldstein, R. E., & Goriely, A. (2006). Dynamic buckling of morphoelastic filaments. *Physical Review E*, **74**, 010901. <https://doi.org/10.1103/PhysRevE.74.010901>
- Moulton, D. E., Lessinnes, T., & Goriely, A. (2013). Morphoelastic rods. Part I: A single growing elastic rod. *Journal of the Mechanics and Physics of Solids*, **61**(2), 398–427. <https://doi.org/10.1016/j.jmps.2012.09.017>

減衰 Euler–Bernoulli 梁、軸圧縮座屈、弾性基盤は Abramian et al. (2021) の構成を周期・オーバーダンプへ簡略化した。弧長による $P$ の飽和は階層デモのための拡張である。

手元の PDF（リポジトリルートの `References/euler_bernoulli_buckling/`、git 管理外）:

- `References/euler_bernoulli_buckling/Abramian_et_al_2021_AAM_Euler_Bernoulli_foundation.pdf`
- `References/euler_bernoulli_buckling/Goldstein_Goriely_2006_PRE_morphoelastic_filaments.pdf`
- `References/euler_bernoulli_buckling/Moulton_Lessinnes_Goriely_2013_JMPS_morphoelastic_rods.pdf`

段 4 の $\partial_t h_0=(h-h_0)/\tau_p$ は、Goldstein & Goriely (2006) および Moulton et al. (2013) 式 (48) の固有曲率緩和 $\dot{\hat\kappa}=\eta(\kappa-\hat\kappa)$ の小傾き版である。荷重を外したあとに座屈が残る／$\tau_p=\infty$ なら戻る、という定性も Goldstein & Goriely の morphoelastic buckling と同じである。金属梁の降伏・plastic hinge・springback とは別系統である。

### 公開実装との類似（コード出典の注記）

式・パラメータのうち梁・基盤の骨格は Abramian et al. (2021) の表記に基づく再実装である。Web 検索では、本スクリプトと行単位で近い公開ソースは見つからなかった（他ソフトウェアリポジトリの転載ではない）。

## 数値計算スキーム

- **空間**: 周期境界、FFT（`fft` / `ifft`）。周期積分は $\sum f_i\Delta x$。
- **時間**: 半陰式。曲げと基盤は $h^{n+1}-h_0^n$、圧縮は $P^n$。$h_0$ は $h^{n+1}$ へ陰的に緩和する。
- **$P_0$**: 純粋梁の最速成長率 $\lambda_{\max}=P_0^2/(4 EI\mu)$ が $\lambda_{\max}\thinspace t_{\mathrm{end}}=\texttt{TARGET\_EFOLDS}$（既定 11）となる値。既定の 60 year では $P_0/P_c\approx 1.7$ で、段 1 の終端 $|h|$ は数 mm。短縮しても同じ規則で $P_0$ を決める。
- **短縮**: 環境変数 `EULER_BUCKLING_STEPS`。$t_{\mathrm{end}}$ が $t_{\mathrm{release}}$ 未満なら段 4 は除荷しない。

## パラメータ一覧

モジュール先頭の定数（論文 M1 代表値に基づく）。

| 識別子 | 記号 | 既定値 | 単位 | 意味 |
|--------|------|--------|------|------|
| `L_MM` | $L$ | 100 | mm | 領域長（投影長） |
| `N_GRID` | — | 1000 | — | 格子点数 |
| `DT` | $\Delta t$ | 0.05 | year | 時間刻み |
| `T_MAX` | $t_{\mathrm{end}}$ | 60 | year | 終了時刻 |
| `R_I_MM` | $r_i$ | 1.5 | mm | 管の内半径 |
| `T_W_MM` | $t_w$ | 0.1 | mm | 壁厚（外半径 $r_o=r_i+t_w$） |
| `I_SECOND` | $I$ | $\tfrac{\pi}{4}(r_o^4-r_i^4)$ | mm⁴ | 断面二次モーメント（幾何から導出） |
| `S_AREA` | $S$ | $\pi(r_o^2-r_i^2)$ | mm² | 断面積（幾何から導出） |
| `E_YOUNG` | $E$ | 1.0 | N/mm² | ヤング率 |
| `K_S` | $k_s$ | 0.001 | N/mm³ | Winkler 基盤剛性（段 2–4） |
| `MU` | $\mu$ | 0.016 | N·year/mm² | 減衰（オーバーダンプ）係数 |
| `NU_ELONGATION_MM_PER_YR` | $\nu$ | 0.612 | mm/year | 伸長速度 $\Delta L=\nu t$ |
| `TAU_P_YEAR` | $\tau_p$ | 2 | year | 段 4 の再編成の時定数 |
| `T_RELEASE_YEAR` | $t_{\mathrm{release}}$ | 52 | year | 段 4 の除荷時刻 |
| `TARGET_EFOLDS` | — | 11 | — | 段 1 の最速モードの増幅（$e$ の指数）から $P_0$ を決める |
| `SIGMA_DT_MAX` | — | 0.2 | — | $P_0$ 決定時の上限 $\lambda_{\max}\Delta t\le 0.2$ |
| `IC_STD` | — | 0.001 | mm | 初期摂動の標準偏差 |
| `RNG_SEED` | — | 1 | — | 乱数シード |
| `RECORD_STRIDE` | — | 20 | — | 記録間隔（ステップ） |

$\tau_p=2\thinspace\mathrm{year}$ では $h_0$ が $h$ に近づき、$L_{\mathrm{arc}}(h)-L_0$ は小さくなる。両者が一致した極限では、残る圧縮は $(ES/L_0)\Delta L$ である。$t_{\mathrm{release}}$ 以降は $P=0$ とする。弾性の対照（$h_0=0$）は同じ時刻に除荷し、60 year までに $|h|$ がサブ mm まで戻る。段 4 では座屈形状が残る。

## 出力

- `results/euler_bernoulli_buckling_hierarchy.png` — 4 段。各行は $h(x,t)$（$t=0$ が下）、数時刻の $h(x)$、荷重 $P(t)$。段 4 には最終 $h_0$ と弾性除荷の最終形状を重ねる。荷重の縦軸は 4 段で共通。
- `results/euler_bernoulli_buckling.png` — 段 3 単独。$h(x,t)$ と $P(t)$、$\bar P=ES\Delta L/L$。

## 実行

```bash
cd python/1_continuous_scheme/1_3_biharmonic_term/euler_bernoulli_buckling
python3 euler_bernoulli_buckling.py
```

| 環境変数 | 既定 | 意味 |
|----------|------|------|
| `EULER_BUCKLING_STEPS` | 未設定（`round(T_MAX/DT)`=1200） | 積分ステップ数の上書き（短縮） |


## 2D pattern stock

- 分類4のx-t plotを100%
