# 1次元 Hubbard 模型のスピン射影

実数のスレーター行列式で $M=0$ の部分空間を扱う。各スピンの占有軌道数は同じとする。ハミルトニアンは最近接ホッピング $-t$ とオンサイト相互作用 $U n_{i\uparrow} n_{i\downarrow}$ からなる。PBC は端点も結び、2 サイト系は既存の UHF と同じく結合を 1 本とする。

## UHF と初期軌道

`uhf.jl` の SCF を利用する。各スピンの Fock 行列は $T+U\operatorname{diag}(n_{-\sigma})$ で、対角化して低い固有値から占有する。出力密度と入力密度の最大絶対差で収束を判定し、未収束なら密度を線形混合する。SCF は占有・非占有軌道を固有値順に返す。初期密度には平均値を差し引いた交互の磁化を加える方法と、既存の密度 CSV を読む方法がある。手動初期化では、指定区間の上下スピン密度を入れ替えてドメインウォールを挿入できる。

既定の射影計算は収束した UHF 軌道を使う。射影計算には、QR 分解で得た乱数直交軌道や、保存済みの完全軌道基底も指定できる。PAV はこの初期軌道で射影エネルギーを評価する。VAP は同じ評価から開始して軌道を変分最適化する。

## 一重項射影の離散化

$M=0$ のブラとケットでは Euler 角の $z$ 軸回転が消える。残る回転は $R_y(\beta)=e^{-i\beta S^y}$ であり、$x=\cos\beta$ を用いると一重項射影の核は $(1/2)\int_{-1}^{1} dx$ で積分できる。

最大スピンは $S_{\max}=\min(N_\uparrow,L-N_\uparrow)$ なので、核は $x$ の高々 $S_{\max}$ 次の多項式になる。$2r-1\ge S_{\max}$ を満たす最小の節点数は $r=\lceil(S_{\max}+1)/2\rceil$。節点 $x_k$ は Jacobi 行列の固有値に等しい $P_r(x)$ の零点とする。

| `projection_method` | 一重項射影の重み $w_k$ |
| --- | --- |
| `:linear_system` | Jacobi 行列の固有値のみを求め、三項間漸化式で $G_{kS}=P_S(x_k)$ を $S=0,\ldots,r-1$ について生成し、$G^\mathsf{T}w=e_0$ を解く。Gauss–Legendre 節点ではこの重みで高次の項も消える。 |
| `:quadrature` | Golub–Welsch 法で Jacobi 行列の固有値と固有ベクトルを同時に求め、正規化固有ベクトルの第 1 成分の二乗を使う。通常の Gauss–Legendre 重みの半分に相当する。 |

同じ節点に対して両手法は丸め誤差の範囲で一致する。射影係数は VAP の反復前に一度だけ生成する。

## 半スピン射影

半スピン射影では $P_{\mathrm{even}}=(1+R_y(\pi))/2$ を使う。$M=0$ における回転の因子は $P_S(-1)=(-1)^S$ なので、奇数 $S$ 成分が消え、$S=0,2,\ldots$ の成分が残る。[半スピン射影の原理](https://doi.org/10.1002/qua.26889)

$\beta=\pi$ では上下スピンの占有軌道が入れ替わり、その重なり行列が特異になることがある。対応軌道基底で重なりの特異値を $s_i$ とし、片スピンの行列式 $d=\prod_i s_i$ と余因子 $\prod_{j\ne i}s_j$ を使って、規格化前の核を評価する。勾配も余因子を微分して評価する。これにより、重なりがゼロでも残る二体行列要素を含められる。

## 完全スピン射影の核と物理量

占有軌道を上向き、下向きの順にブロック対角に並べた行列を $C$ とし、$C_k=R_y(\beta_k)C$ とする。$B_k=C^\dagger C_k$ を LU 分解し、右からの線形方程式 $M_k B_k=C_k$ を解く。遷移密度は $\rho_k=M_kC^\dagger$。$B_k$ の行列式は各節点で正なので、`logabsdet` と log-sum-exp により、規格化した重み $q_k=w_k\det B_k/\sum_j w_j\det B_j$ を計算する。

規格化ハミルトニアン核は

$$
h_k=\operatorname{Tr}(\mathcal T\rho_k)+U\sum_i\left(
\rho_{k,ii}^{\uparrow\uparrow}\rho_{k,ii}^{\downarrow\downarrow}
-\rho_{k,ii}^{\uparrow\downarrow}\rho_{k,ii}^{\downarrow\uparrow}\right).
$$

射影エネルギー $E_0=\sum_k q_k h_k$ は運動エネルギーと相互作用エネルギーに分けて記録する。全電子密度、二重占有率、スピン相関は、遷移密度から Wick の定理で評価した核を $q_k$ で平均する。距離別スピン相関は OBC では距離に該当する $L-l$ 組、PBC では周期添字を使った $L$ 組の平均を取る。生成行列式の電子密度と局所磁化も求める。一重項の局所磁化はゼロであり、生成行列式の局所磁化とは区別する。

射影の検算にはサイト対全体でスピン相関を足し合わせた $\langle S^2\rangle$ を用いる。射影前の生成行列式では $N_\uparrow-\lVert C_\uparrow^\dagger C_\downarrow\rVert_F^2$ を求め、VAP の前後で比較できるようにする。

## VAP の軌道最適化

遷移 Fock 行列 $F_k$ を使ってブラ側の解析的勾配を求める。対角スピンブロックは $T+U\operatorname{diag}(\rho_{k,ii}^{-\sigma,-\sigma})$、非対角ブロックは $-U\operatorname{diag}(\rho_{k,ii}^{\sigma,-\sigma})$ である。

$$
\Gamma=\sum_k q_k\left[F_k M_k-\rho_k F_k M_k+(h_k-E_0)M_k\right],\qquad
g_\sigma=(C_\sigma^{\mathrm{vir}})^\dagger\Gamma_\sigma.
$$

### L-BFGS による探索方向

VAP が変分最適化するのは、上下スピンそれぞれの占有部分空間である。占有軌道同士の回転でスレーター行列式は全体の位相を除いて変わらないため、占有・非占有軌道を混ぜる回転を変分変数に取る。数学的には、二つの Grassmann 多様体の直積上で射影エネルギー $E_0$ を最小化する。

ブラとケットの両方が軌道に依存するため、実数軌道での方向微分は $\mathrm dE_0=2\sum_\sigma\langle g_\sigma,\mathrm d\kappa_\sigma\rangle_F$ になる。`optimize_vap` は $G_\sigma=2g_\sigma$ を上下スピンの順に横に連結し、$G=[G_\uparrow\ G_\downarrow]$ として扱う。連結行列の Frobenius 内積は両スピンの内積の和になるので、両方の探索方向をまとめて求められる。

軌道をどれだけ動かしたかを表す $s_i$ と、その更新で勾配がどれだけ変わったかを表す $y_i$ の組から、エネルギーの局所的な曲率を推定する。`lbfgs_direction` はこれらの組を使って逆 Hessian 近似 $H$ と勾配の積 $HG$ を計算する。逆 Hessian 行列の作用は次の二重ループ再帰で求める。[L-BFGS の再帰（Nocedal）](https://courses.grainger.illinois.edu/ece544na/fa2014/nocedal80.pdf#page=7)

1. $z=G$ とし、保存した組を新しい順にたどる。$c_i=\langle s_i,y_i\rangle_F$ とおき、$\alpha_i=\langle s_i,z\rangle_F/c_i$ を保存して $z\leftarrow z-\alpha_i y_i$ とする。
2. 最新の組を $(s_j,y_j)$ とし、$z\leftarrow(c_j/\lVert y_j\rVert_F^2)z$ とする。この係数が初期逆 Hessian 近似のスケールになる。
3. 保存した組を古い順にたどる。$\beta_i=\langle y_i,z\rangle_F/c_i$ として $z\leftarrow z+(\alpha_i-\beta_i)s_i$ と更新する。最後の $z=HG$ の符号を反転し、探索方向 $p=-z$ を得る。

初回など履歴が空のときは $p=-G$ とする。履歴から求めた方向の $-\langle G,p\rangle_F$ が有限の正数にならない場合は、履歴を消去して $p=-G$ に戻す。

### 軌道回転と直線探索

`optimize_vap` は刻み幅 $\eta$ を探索方向に掛け、上下スピンの回転パラメータ $\kappa_\sigma=\eta p_\sigma$ に分ける。`rotate_basis` は各スピンの完全軌道基底 $\mathcal C_\sigma=[C_\sigma^{\mathrm{occ}}\ C_\sigma^{\mathrm{vir}}]$ を更新する。

$$
\mathcal C_\sigma^{\mathrm{new}}=\mathcal C_\sigma
\exp\begin{pmatrix}0&-\kappa_\sigma^\dagger\\\kappa_\sigma&0\end{pmatrix}
$$

指数の中の行列は反対称なので、行列指数は直交行列になる。したがって回転後の基底も規格直交性を保つ。

各反復では既定値 $\eta=1$ から試し、試行軌道で射影エネルギーと勾配を評価する。エネルギー差 $\Delta E=E_{\mathrm{trial}}-E_0$ が Armijo 条件 $\Delta E\le c_{\mathrm A}\eta\langle G,p\rangle_F$（既定値 $c_{\mathrm A}=10^{-4}$）を満たせば採択する。予測減少量 $-\eta\langle G,p\rangle_F$ と $|\Delta E|$ がともに丸め誤差の許容範囲内なら、勾配ノルムが減少するか収束閾値を下回った試行も採択する。採択できなければ $\eta$ を半分にして再試行し、$10^{-12}$ を下回ると `:line_search_failed` で終了する。これらの値は `VAP_SETTINGS` で設定できる。

### 曲率履歴の更新と収束判定

回転前後の勾配は、異なる占有部分空間の接空間に属する。行列指数が与える測地線に沿って占有・非占有基底を共に回転させると、接ベクトルを平行移動しても回転後の基底での成分は同じになる。そのため、採択後の基底で $s=\eta p$、$y=G_{\mathrm{new}}-G$ をそれぞれ配列の積と差で求められる。[Grassmann 多様体上の平行移動（Edelman ほか）](https://math.mit.edu/~edelman/publications/geometry_of_algorithms.pdf#page=13)

$\langle s,y\rangle_F$ が有限の正数なら、その組を曲率履歴に加える。正の曲率条件は逆 Hessian 近似の正定値性を保つために使う。履歴は既定で最大 10 組で、新しい組を追加して上限を超えるときは最も古い組を取り除く。

採択ごとに全エネルギー、エネルギー差、$\max_\sigma\lVert g_\sigma\rVert_F$、刻み幅、規格直交誤差 $\max_\sigma\lVert\mathcal C_\sigma^\dagger\mathcal C_\sigma-I\rVert_F$ を記録する。既定の収束条件は $\max_\sigma\lVert g_\sigma\rVert_F<10^{-8}$ かつ $|\Delta E|\le 10^{-10}$。初期状態も同じ条件で判定し、その時点の $\Delta E$ はゼロとして扱う。最大更新回数までに条件を満たさなければ `:max_iterations` で終了する。収束先は初期軌道に依存する。

既定の 50 サイト OBC の計算では、最初の更新で $\eta=0.25$ を採択し、2 回目から 9 回目までは $\eta=1$ を採択した。9 回目の勾配ノルムは約 $6.25\times10^{-9}$ だった。[最急降下法とのエネルギー比較](energy_comparison.md)

数式の導出は [完全スピン射影 VAP](completed_spin_projection_VAP.md)、実行設定と出力の説明は [パラメータマニュアル](parameters.md) を参照。
