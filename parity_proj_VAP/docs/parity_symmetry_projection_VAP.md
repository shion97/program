# 空間反転演算子
1次元Hubbardモデルにおいて各サイト番号を
$$
i=1,2,3,\dots,L
$$
とすると、中心に関する空間反転について
$$
\bar i=L+1-i
$$
と定義する。ここで${}L{}$が偶数ならボンド中心(対称の軸がサイト間にある)、奇数ならサイト中心(対称の軸がサイト上にある)である。

生成演算子に対する空間反転演算子の作用は
$$
\hat{\mathcal I}c_{i\sigma}^\dagger
\hat{\mathcal I}^{-1}
=c_{\bar i\sigma}^\dagger
$$
である。空間反転の2回かけると元に戻るため
$$
\mathcal{\hat I}^2=\hat{1}
$$
である。また、空間反転演算子はユニタリ行列であり、
$$
\mathcal{\hat{I}^\dagger}=\hat{I}^{-1}=\hat{I}
$$
となる。よって空間反転演算子の固有値は
$$
\hat{I}\ket{\Phi}=\xi \ket{\Phi}  
$$
となり、
$$
\xi=
\begin{cases}
+1　(\text{ 空間に対して対称な状態,偶パリティ })\\
-1　(\text{ 空間に対して反対称な状態,奇パリティ })
\end{cases}
$$
# 空間反転行列

空間反転行列をの行列要素を
$$
J_{ij}=\delta_{i,L+1-j}
$$
とする。するとその行列は
$$
J=
\begin{pmatrix}
0&0&\cdots&0&1\\
0&0&\cdots&1&0\\
\vdots&\vdots&\ddots&\vdots&\vdots\\
0&1&\cdots&0&0\\
1&0&\cdots&0&0
\end{pmatrix}
\in\mathbb R^{L\times L}
$$
となる。また、この行列は
$$
J^\dagger=J,\qquad J^2=I_L
$$
を満たす。スピン自由度を含めて構成すると
$$
\mathcal{J}=
\begin{pmatrix}
J & O \\
O & J
\end{pmatrix}
\in \mathbb{R}^{2L\times 2L}
$$
である。よって空間反転後の全占有軌道行列は
$$
C_1=\mathcal JC
=
\begin{pmatrix}
JC_\uparrow&O\\
O&JC_\downarrow
\end{pmatrix}
$$
となる。

# ハミルトニアンとの交換関係
PBC,OBCのいずれも中心に関する空間反転演算子と以下の交換関係が成り立つ。
$$
\left[ \hat{H},\hat{I} \right]=0
$$
また、PBCにおいては反転する軸の基準を中心以外に取ったとしても上記の交換関係が一般に成り立つ。

# UHFによって対称性は破られているか

局所磁化について
$$
\begin{aligned}
m_i
&=\langle\Phi|\hat{\mathcal I}^\dagger
\hat{\mathcal I}\hat m_i
\hat{\mathcal I}^\dagger\hat{\mathcal I}
|\Phi\rangle\\
&=\xi^*\xi
\langle\Phi|\hat m_{\bar i}|\Phi\rangle\\
&=m_{\bar i}
\end{aligned}
$$
となる。よって、対称性を持つとき、
$$
m_i=m_{\bar{i}}
$$
が成り立つ。

反強磁性UHF解の局所磁化を、
$$
m_i=(-1)^i M_i
\qquad(M\neq0)
$$
とする。

このとき、空間反転後の局所磁化は、
$$
\begin{aligned}
m_{\bar i}
&=(-1)^{L+1-i}m\\
&=(-1)^{L+1}(-1)^im\\
&=-(-1)^im\\
&=-m_i
\end{aligned}
$$
となる。ただし、$L$ が偶数であることを用いた。
したがって、
$$
m_{\bar i}=-m_i\neq m_i
$$
となり、先ほど求めた空間反転対称性を持つための必要条件に矛盾する。
よって、
$$
\hat{\mathcal I}|\Phi_{\mathrm{UHF}}\rangle
\neq\pm|\Phi_{\mathrm{UHF}}\rangle
$$
である。

# 空間反転対称性射影演算子

パリティ${}\xi{}$への射影演算子は、
$$
\hat{P}^{\xi}=\frac{1}{2}\left( \hat{1}+\xi \hat{\mathcal{I}} \right)
$$
と表現できる。

# 射影後の規格化された多電子波動関数

射影後の規格化された多電子波動関数は
$$
|\Psi_\xi[C]\rangle
=
\frac{\hat P^\xi|\Phi\rangle}
{\sqrt{\langle\Phi|\hat P^\xi|\Phi\rangle}}
$$
であり、演算子を代入すると
$$
|\Psi_\xi[C]\rangle
=
\frac{|\Phi\rangle+\xi|\Phi(1)\rangle}
{\sqrt{2\left(
1+\xi\langle\Phi|\Phi(1)\rangle
\right)}}
$$
と表現できる。

# エネルギー汎関数

射影後のエネルギー汎関数は
$$
\begin{aligned}
E_\xi[C]
&=\langle\Psi_\xi[C]|\hat H|\Psi_\xi[C]\rangle\\
&=\frac{
\langle\Phi|\hat H\hat P^\xi|\Phi\rangle
}{
\langle\Phi|\hat P^\xi|\Phi\rangle
}
\end{aligned}
$$
であり、射影演算子を代入すると
$$
E_\xi[C]=
\frac{
\langle\Phi|\hat H|\Phi\rangle+
\xi\langle\Phi|\hat H\hat{\mathcal I}|\Phi\rangle
}{
1+\xi\langle\Phi|\hat{\mathcal I}|\Phi\rangle
}
$$
である。

# ノルム核とハミルトニアン核

空間反転の回数 $k=0,1$ を用いると、
$$
|\Phi(k)\rangle
=\hat{\mathcal I}^{k}|\Phi\rangle
$$
である。また、占有軌道行列は
$$
C_k=\mathcal J^k C
$$
とする。よって、他の対称性射影での定義と同様に、
$$
\begin{aligned}
\mathcal N_k
&\equiv\langle\Phi|\Phi(k)\rangle\\
\mathcal H_k
&\equiv\langle\Phi|\hat H|\Phi(k)\rangle\\
h_k
&\equiv\frac{\mathcal H_k}{\mathcal N_k}
\end{aligned}
$$
である。空間反転対称性射影演算子の定義より、射影係数${}w_k{}$は
$$
w_k=\frac{1}{2}\xi^k
$$
である。よって、ノルム核とハミルトニアン核は
$$
\begin{aligned}
\mathcal N_\xi[C]
&=\sum_{k=0}^1w_k\mathcal N_k\\
\mathcal H_\xi[C]
&=\sum_{k=0}^1w_k\mathcal H_k
\end{aligned}
$$
であり、これらを用いてエネルギー汎関数は
$$
E_\xi[C]
=
\frac{
\displaystyle\sum_{k=0}^1w_k\mathcal N_kh_k
}{
\displaystyle\sum_{k=0}^1w_k\mathcal N_k
}
$$
## 重なり行列
重なり行列${}B_k{}$は
$$
B_k=C^\dagger C_k
$$
である。空間反転でスピン混合は起きないため、
$$
B_k=
\begin{pmatrix}
C_\uparrow^\dagger J^k C_\uparrow&O\\
O&C_\downarrow^\dagger J^k C_\downarrow
\end{pmatrix}
$$
となる。ブロック行列を用いると
$$
B_k=
\begin{pmatrix}
B_{k,\uparrow}&O\\
O&B_{k,\downarrow}
\end{pmatrix}
$$
と表現できる。${}k=0{}$のとき、対角成分は単位行列となる。また、${}k=1{}$のとき、空間反転行列はエルミート行列であることから、
$$
B_{1,\sigma}^\dagger
=(C_\sigma^\dagger JC_\sigma)^\dagger
=C_\sigma^\dagger JC_\sigma
=B_{1,\sigma}
$$
となるため、重なり行列${}B_k{}$はエルミート行列である。この行列は必ずしも正則とは限らない。

## ノルム核

ブロック対角行列の行列式の性質より
$$
\mathcal N_k
=\det{B_k}=\det B_{k,\uparrow}\det B_{k,\downarrow}
$$
である。よって、射影後のノルム核は
$$
\mathcal N_\xi
=
\frac12
\left(
1+\xi\det B_{1,\uparrow}\det B_{1,\downarrow}
\right)
$$
である。

## 状態間密度行列

$$
\rho_k=C_kB_k^{-1}C^\dagger
$$
で定義され、行列は
$$
\rho_k=
\begin{pmatrix}
\rho_k^{\uparrow\uparrow}&O\\
O&\rho_k^{\downarrow\downarrow}
\end{pmatrix}
$$
である。

## 規格化ハミルトニアン核

$$
\begin{aligned}
h_k={}&
\operatorname{Tr}(T\rho_k^{\uparrow\uparrow})
+\operatorname{Tr}(T\rho_k^{\downarrow\downarrow})\\
&+U\sum_{i=1}^L
\rho_{k,ii}^{\uparrow\uparrow}
\rho_{k,ii}^{\downarrow\downarrow}
\end{aligned}
$$
と定義される。

## ハミルトニアン核

ハミルトニアン核は、重なり核、規格化ハミルトニアン核を用いて
$$
\mathcal H_k=\mathcal N_kh_k
$$
と書ける。
# 射影エネルギー汎関数

射影エネルギー汎関数を具体的に書くと
$$
E_\xi[C]
=
\frac{h_0+\xi\mathcal N_{k=1}h_1}
{1+\xi\mathcal N_{k=1}}
$$
である。

# 変分

射影エネルギー汎関数の変分は
$$
\begin{aligned}
\delta E_\xi
&=\frac{1}{\mathcal N_\xi}
(\delta\mathcal H_\xi-E_\xi\delta\mathcal N_\xi)\\
&=\frac{1}{\mathcal N_\xi}
\sum_{k=0}^1w_k
(\delta\mathcal H_k-E_\xi\delta\mathcal N_k)
\end{aligned}
$$
である。ブラ側の${}C^\dagger{}$のみについて変分を考えればよく、
$$
\delta E_\xi
=2\operatorname{Re}[\delta_{\mathrm{bra}}E_\xi]
$$
である。
## ノルム核の変分
$$
\delta_{\mathrm{bra}}\mathcal N_k
=
\mathcal N_k\operatorname{Tr}
\left[
C_kB_k^{-1}(\delta C^\dagger)
\right]
$$
## 状態間密度行列の変分
$$
\delta_{\mathrm{bra}}\rho_k
=
C_kB_k^{-1}(\delta C^\dagger)
(I_{2L}-\rho_k)
$$
## 規格化ハミルトニアン核の変分
$$
\delta_{\mathrm{bra}}h_k
=
\operatorname{Tr}
[F_k\delta_{\mathrm{bra}}\rho_k]
$$
ここで、${}F_k{}$は遷移Fock行列であり、
$$
F_k=
\begin{pmatrix}
T+UD_k^{\downarrow\downarrow}&O\\
O&T+UD_k^{\uparrow\uparrow}
\end{pmatrix}
$$
と表現される。${}D^{\alpha\tau}_k{}$は
$$
D_k^{\sigma\tau}
=
\operatorname{diag}
\left(
\rho_{k,11}^{\sigma\tau},
\ldots,
\rho_{k,LL}^{\sigma\tau}
\right)
$$
である。

# 勾配行列

軌道勾配行列を$\Gamma$として以下のように定義する。
$$
\Gamma
\equiv
\frac{\partial E_\xi}{\partial C^*}
$$
これを用いると、行列形式では
$$
\delta E_\xi
=
2\mathrm{Re}
\left[\operatorname{Tr}
(\Gamma\delta C^\dagger)
\right]$$
と表される。ここで$\Gamma$は
$$
\begin{aligned}
\Gamma={}&
\frac{1}{\mathcal N_\xi}
\sum_{k=0}^1w_k\mathcal N_k\\
&\times
\left[
(I_{2L}-\rho_k)F_k
+(h_k-E_\xi)I_{2L}
\right]C_kB_k^{-1}
\end{aligned}
$$
である。空間反転対称性射影では用いる行列がどれもブロック対角行列であるため、
$$
\Gamma=
\begin{pmatrix}
\Gamma_\uparrow&O\\
O&\Gamma_\downarrow
\end{pmatrix}
$$
と書くことができる。行列の次元は
$$
\Gamma_\sigma=\mathbb{C}^{L\times N_\sigma}
$$
である。

# 勾配と停留条件

ラグランジュの未定乗数法のによる停留条件は
$$
(I_L-C_\sigma C_\sigma^\dagger)
\Gamma_\sigma=0
$$
である。

非占有軌道をまとめた行列を $C_\sigma^{\mathrm{vir}}$ とし、
$$
\mathcal C_\sigma=
\begin{pmatrix}
C_\sigma&C_\sigma^{\mathrm{vir}}
\end{pmatrix}
$$
とする。この行列は
$$
\mathcal C_\sigma^\dagger\mathcal C_\sigma=I_L
$$
を満たす。軌道回転パラメータに対する勾配は、
$$
g_\sigma
=
(C_\sigma^{\mathrm{vir}})^\dagger
\Gamma_\sigma
$$
である。この${}g_\sigma{}$を用いた停留条件は、
$$
g_\uparrow=0,\qquad g_\downarrow=0
$$
となる。

# 軌道更新
方法は最急降下法やL-BFGS法など様々存在している。過去の計測から、L-BFGS法は最急降下法に比べて実行時間が早く、また同じ収束結果を示した。

# 重なり行列の正則性

重なり行列${}B_k{}$は
$$
B_k=
\begin{pmatrix}
C_\uparrow^\dagger J^k C_\uparrow&O\\
O&C_\downarrow^\dagger J^k C_\downarrow
\end{pmatrix}
$$
と定義されている。この行列は正則とは限らない。例えば、完全なネール状態の偶数サイトのhalf-fillingにおけるボンド中心反転では正則でない。
$$
|\Phi\rangle=
\prod_{j=1}^{L/2}
c^\dagger_{2j-1,\uparrow}
c^\dagger_{2j,\downarrow}
|0\rangle
$$
と表現すると
$$
\hat{\mathcal I}|\Phi\rangle
=
(-1)^{L(L-1)/2}
\prod_{j=1}^{L/2}
c^\dagger_{2j-1,\downarrow}
c^\dagger_{2j,\uparrow}
|0\rangle
$$
であり、これを用いて重なり核(重なり行列の行列式)を表現すると
$$
\mathinner{\langle \Phi |}\hat{I}\mathinner{|\Phi \rangle }=(-1)^{L(L-1)/2}\mathinner{\langle 0|}\left(\prod _{k=1}^{N_{e}/2}c_{2k,\downarrow }c_{2k-1,\uparrow }\right)\left(\prod _{k=1}^{N_{e}/2}c_{N_{e}-2k+2,\uparrow }^{\dagger }c_{N_{e}-2k+1,\downarrow }^{\dagger }\right)\mathinner{|0\rangle }
$$
である。反交換関係
$$
\{c_{1,\uparrow },c_{j,\sigma }^{\dagger }\}=\delta _{1,j}\delta _{\uparrow ,\sigma }
$$
を用いて右の${}\ket{0}{}$に向かって交換していくと、生成演算子の中に${}c_{1,\uparrow}^\dagger{}$は存在しないので最終的に
$$
c_{i,\uparrow}\ket{0}=0
$$
となり、この行列式は0になることが分かり、正則でない。

## ハミルトニアン核

ハミルトニアン核は重なり核と規格化ハミルトニアン核の積で表現できるが、重なり核が0であってもハミルトニアン核が0とは限らない。

ここでは並進対称性射影の資料で用いた余因子行列によって表現する。

正則行列については、
$$
\operatorname{adj}(B)=\det(B)B^{-1}
$$
が成立する。各スピンについて、非規格化状態間密度行列を
$$
\widetilde\rho_k^{\sigma\sigma}
\equiv
C_{k,\sigma}\operatorname{adj}(B_{k,\sigma})
C_\sigma^\dagger
$$
と定義する。$B_{k,\sigma}$ が正則な場合は、
$$
\widetilde\rho_k^{\sigma\sigma}
=\mathcal N_{k,\sigma}\rho_k^{\sigma\sigma}
$$
となる。この式をハミルトニアン核に代入すると、全ての逆行列が消去でき、
$$
\begin{aligned}
\mathcal H_k={}&
\mathcal N_{k,\downarrow}
\operatorname{Tr}(T\widetilde\rho_k^{\uparrow\uparrow})\\
&+\mathcal N_{k,\uparrow}
\operatorname{Tr}(T\widetilde\rho_k^{\downarrow\downarrow})\\
&+U\sum_i
\widetilde\rho_{k,ii}^{\uparrow\uparrow}
\widetilde\rho_{k,ii}^{\downarrow\downarrow}
\end{aligned}
$$
となる。この式は $B_{k,\sigma}$ が特異行列の場合にも成立する。
## 特異行列の場合の変分

特異行列を厳密に扱う場合は、前述の逆行列を含む $\Gamma_\sigma$ の式ではなく、非規格化された, $\mathcal H_k,\mathcal N_k$ を直接変分する。

ノルム核については、
$$
\delta\mathcal N_{k,\sigma}
=
\operatorname{Tr}
\left[
\operatorname{adj}(B_{k,\sigma})
\delta B_{k,\sigma}
\right]
$$
となる。これはJacobiの公式の逆行列を用いない表現である。また、ブラ側の変分について、
$$
\delta B_{k,\sigma}
=(\delta C_\sigma^\dagger)C_{k,\sigma}
$$
であるため、
$$
\begin{aligned}
\delta\widetilde\rho_k^{\sigma\sigma}
={}&
C_{k,\sigma}
\big[\delta\operatorname{adj}(B_{k,\sigma})\big]
C_\sigma^\dagger\\
&+
C_{k,\sigma}
\operatorname{adj}(B_{k,\sigma})
\delta C_\sigma^\dagger
\end{aligned}
$$
となる。余因子行列は
$$
\operatorname{adj}(B)_{ij}
=
(-1)^{i+j}\det B^{(j|i)}
$$
とする。ここで $B^{(j|i)}$ は第 $j$ 行と第 $i$ 列を除いた小行列である。Jacobiの公式から、
$$
\begin{aligned}
\delta\operatorname{adj}(B)_{ij}
={}&(-1)^{i+j}\\
&\times\operatorname{Tr}
\left[
\operatorname{adj}(B^{(j|i)})
\delta B^{(j|i)}
\right]
\end{aligned}
$$
となる。これらを用いることにより、
$$
\delta_{\mathrm{bra}}E_\xi
=
\frac{
\displaystyle\sum_{k=0}^1w_k
(\delta\mathcal H_k-E_\xi\delta\mathcal N_k)
}{\mathcal N_\xi}
$$
を逆行列を用いずに表現でき、軌道勾配を求めることができる。

# 射影後のノルム

重なり行列の正則性だけでなく、射影後のノルム
$$
\mathcal N_\xi
=
\frac12
\left(
1+\xi\det B_{1,\uparrow}\det B_{1,\downarrow}
\right)
$$
が0になる可能性もある。例えば、元のスレーター行列式が既に偶パリティの固有状態なら、
$$
\hat{\mathcal I}|\Phi\rangle=|\Phi\rangle
$$
であるため、
$$
\mathcal N_+=1,\qquad \mathcal N_-=0
$$
となる。そのため、奇パリティ射影を行うとエネルギー汎関数が定義できなくなる。

# 物理量

今までの定義に従って、
$$
p_k=
\frac{w_k\mathcal N_k}{\mathcal N_\xi}
$$
とすると、空間反転演算子との交換関係が0である任意の演算子を${}\hat{X}{}$とし、
$$
X_k=
\frac{\langle\Phi|\hat X|\Phi(k)\rangle}
{\mathcal N_k}
$$
を用いて、
$$
\langle\hat X\rangle_\xi
=\sum_{k=0}^1p_kX_k
$$
である。
## エネルギー

運動エネルギーおよび相互作用エネルギーは空間反転に対して不変であるため、
$$
E_{\mathrm{kin}}
=
\sum_{k=0}^1p_k
\sum_\sigma
\operatorname{Tr}(T\rho_k^{\sigma\sigma})
$$
$$
E_{\mathrm{int}}
=
U\sum_{k=0}^1p_k
\sum_{i=1}^L
\rho_{k,ii}^{\uparrow\uparrow}
\rho_{k,ii}^{\downarrow\downarrow}
$$
となる。全エネルギーは、
$$
E_{\mathrm{VAP}}
=E_{\mathrm{kin}}+E_{\mathrm{int}}
$$
である。

## 空間反転に対して不変でない演算子

サイト $i$ の電子密度演算子については、
$$
\hat{\mathcal I}\hat n_i\hat{\mathcal I}^{-1}
=\hat n_{\bar i}
$$
であり、一般に
$$
[\hat n_i,\hat{\mathcal I}]\neq0
$$
となる。したがって、スピン射影VAPにおける局所電子密度の式を、そのまま流用することはできない。

そこで、任意の演算子について、空間反転に対して偶対称な成分を
$$
\hat X_+
=\frac12
\left(
\hat X+\hat{\mathcal I}\hat X\hat{\mathcal I}^{-1}
\right)
$$
奇対称な成分を
$$
\hat X_-
=
\frac12
\left(
\hat X-
\hat{\mathcal I}\hat X\hat{\mathcal I}^{-1}
\right)
$$
のように定義する。これらは${}\hat{X}=\hat{X}_++\hat{X}_-{}$という式を満たす。また、この分解を用いて期待値を取ると、
$$
\langle\Psi_\xi|\hat X|\Psi_\xi\rangle
=
\langle\Psi_\xi|\hat X_+|\Psi_\xi\rangle
$$
が成立する(奇対称の期待値は0)。${}\hat{X}_+{}$は空間反転に対して不変なので、
$$
\langle\hat X\rangle_\xi
=
\frac{
\displaystyle\sum_{k=0}^1
w_k\langle\Phi|\hat X_+|\Phi(k)\rangle
}{\mathcal N_\xi}

$$
となる。
## 全電子密度
前述の結果より、
$$
n_i
=\frac12
\sum_{k=0}^1p_k\sum_\sigma
\left(
\rho_{k,ii}^{\sigma\sigma}
+\rho_{k,\bar i\bar i}^{\sigma\sigma}
\right)
$$
である。この式より、必ず
$$
n_i=n_{\bar i}
$$
となる。
## 局所磁化
局所磁化を
$$
m_i=\langle\hat n_{i\uparrow}-\hat n_{i\downarrow}\rangle_\xi
$$
と定義すると、
$$
\begin{aligned}
m_i=\frac12\sum_{k=0}^1p_k\big(
&\rho_{k,ii}^{\uparrow\uparrow}
-\rho_{k,ii}^{\downarrow\downarrow}\\
+&\rho_{k,\bar i\bar i}^{\uparrow\uparrow}
-\rho_{k,\bar i\bar i}^{\downarrow\downarrow}
\big)
\end{aligned}
$$
となる。空間反転対称性射影を行うと、
$$
m_i=m_{\bar i}
$$
が成立する。スピン射影とは異なり、空間反転対称性射影だけで全てのサイトの局所磁化が0になるとは限らない。

## 二重占有率
$$
d_i=
\langle\hat n_{i\uparrow}\hat n_{i\downarrow}\rangle_\xi
$$
についても同様に、
$$
\begin{aligned}
d_i=\frac12\sum_{k=0}^1p_k\big(
&\rho_{k,ii}^{\uparrow\uparrow}
\rho_{k,ii}^{\downarrow\downarrow}\\
+&\rho_{k,\bar i\bar i}^{\uparrow\uparrow}
\rho_{k,\bar i\bar i}^{\downarrow\downarrow}
\big)
\end{aligned}
$$
となる。

 ## スピン相関関数
スピン相関核 $s_{ij,k}$ はスピン射影VAPでの定義と導出結果を流用できる。

ただし、射影後のスピン相関関数は、
$$
C_{ij}^{\mathrm{spin}}
=\frac12\sum_{k=0}^1p_k
\left(
s_{ij,k}+s_{\bar i\bar j,k}
\right)
$$
となる。