# 1次元 Hubbard 模型の完全スピン射影

実数のスレーター行列式で $M=0$ の部分空間を扱う。各スピンの占有軌道数は同じとする。ハミルトニアンは最近接ホッピング $-t$ とオンサイト相互作用 $U n_{i\uparrow} n_{i\downarrow}$ からなる。PBC は端点も結び、2 サイト系は既存の UHF と同じく結合を 1 本とする。

## UHF と初期軌道

`uhf.jl` の SCF を利用する。各スピンの Fock 行列は $T+U\operatorname{diag}(n_{-\sigma})$ で、対角化して低い固有値から占有する。出力密度と入力密度の最大絶対差で収束を判定し、未収束なら密度を線形混合する。SCF は占有・非占有軌道を固有値順に返す。初期密度には平均値を差し引いた交互の磁化を加える方法と、既存の密度 CSV を読む方法がある。手動初期化では、指定区間の上下スピン密度を入れ替えてドメインウォールを挿入できる。

既定の射影計算は収束した UHF 軌道を使う。射影計算には、QR 分解で得た乱数直交軌道や、保存済みの完全軌道基底も指定できる。PAV はこの初期軌道で射影エネルギーを評価する。VAP は同じ評価から開始して軌道を変分最適化する。

## 一重項射影の離散化

$M=0$ のブラとケットでは Euler 角の $z$ 軸回転が消える。残る回転は $R_y(\beta)=e^{-i\beta S^y}$ であり、$x=\cos\beta$ を用いると一重項射影の核は $(1/2)\int_{-1}^{1} dx$ で積分できる。

最大スピンは $S_{\max}=\min(N_\uparrow,L-N_\uparrow)$ なので、核は $x$ の高々 $S_{\max}$ 次の多項式になる。$2r-1\ge S_{\max}$ を満たす最小の節点数は $r=\lceil(S_{\max}+1)/2\rceil$。節点 $x_k$ は Golub–Welsch 法で求めた $P_r(x)$ の零点とする。

| `projection_method` | 一重項射影の重み $w_k$ |
| --- | --- |
| `:linear_system` | 三項間漸化式で $G_{kS}=P_S(x_k)$ を $S=0,\ldots,r-1$ について生成し、$G^\mathsf{T}w=e_0$ を解く。Gauss–Legendre 節点ではこの重みで高次の項も消える。 |
| `:quadrature` | Jacobi 行列の正規化固有ベクトルの第 1 成分の二乗を使う。通常の Gauss–Legendre 重みの半分に相当する。 |

同じ節点に対して両手法は丸め誤差の範囲で一致する。射影係数は VAP の反復前に一度だけ生成する。

## 核と物理量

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

各スピンの占有部分空間を Grassmann 多様体上の点として扱い、二つの空間の直積上で L-BFGS 法を適用する。Frobenius 内積に対するエネルギー勾配は $G_\sigma=2g_\sigma$ である。直近の採択ステップと勾配差から二重ループ再帰で探索方向 $p=-H G$ を求める。$H$ は逆 Hessian の近似で、保存した履歴が空のときは単位行列を用いる。

刻み幅 $\eta$ と探索方向から回転パラメータを $\kappa_\sigma=\eta p_\sigma$ とし、

$$
\mathcal C_\sigma^{\mathrm{new}}=\mathcal C_\sigma
\exp\begin{pmatrix}0&-\kappa_\sigma^\dagger\\\kappa_\sigma&0\end{pmatrix}
$$

で規格直交性を保つ。この測地線に沿って占有軌道と非占有軌道の基底を共に回転させると、接ベクトルの行列表現を保つことが平行移動に相当する。したがって移動先の接空間では、採択ステップを $s=\eta p$、勾配差を $y=G_{\mathrm{new}}-G$ として計算できる。内積 $\langle s,y\rangle$ が有限の正数の場合に限り履歴に加える。探索方向が数値的に降下方向でなくなった場合は履歴を破棄して負の勾配を用いる。[Grassmann 多様体上の平行移動（Edelman ほか）](https://math.mit.edu/~edelman/publications/geometry_of_algorithms.pdf#page=13) [L-BFGS の再帰（Nocedal）](https://courses.grainger.illinois.edu/ece544na/fa2014/nocedal80.pdf#page=7)

初期方向微分 $\sum_\sigma\langle G_\sigma,p_\sigma\rangle_F$ を用いた Armijo 条件を満たすまで刻み幅を縮める。予測減少量が丸め誤差の範囲に入る場合は、エネルギー差が同じ範囲にあり、勾配ノルムが減少するか収束閾値に達したステップも採択する。各採択ステップで $\max_\sigma\lVert\mathcal C_\sigma^\dagger\mathcal C_\sigma-I\rVert_F$ を記録する。収束には $\max_\sigma\lVert g_\sigma\rVert_F$ と直前のエネルギー差がそれぞれの閾値を満たすことを要求する。収束先は初期軌道に依存する。

数式の導出は [完全スピン射影 VAP](completed_spin_projection_VAP.md)、実行設定と出力の説明は [パラメータマニュアル](parameters.md) を参照。
