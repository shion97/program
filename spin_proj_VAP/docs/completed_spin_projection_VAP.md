# 前提
ここでは1次元HubbardモデルのUHFに対して$S=0$への完全スピン射影をかけることを考える。電子数について、
$$
N_\uparrow=N_\downarrow=\frac{N_e}{2}
$$
とする。

最大全スピン量子数$S_{\mathrm{max}}$は
$$
S_{\max}
=
\min\left(
\frac{N_e}{2},
L-\frac{N_e}{2}
\right)
$$
である。

また、スピンに関する演算子では$\hbar=1$として扱う。

数式の定義について、表記の無いものは一般論または前回のPAVでの実装([[completed_spin_projection_PAV|PAV]])からの流用である。

# PAVとの共通点

## スピン射影演算子

全スピン量子数$S$へのスピン射影演算子は、
$D_{MK}^S$をWignerのD行列として、
$$
\begin{aligned}
\hat P^S_{MK}
={}&\frac{2S+1}{8\pi^2}
\int_0^{2\pi}d\alpha
\int_0^\pi d\beta\,\sin\beta\\
&\times\int_0^{2\pi}d\gamma\,
D^{S*}_{MK}(\alpha,\beta,\gamma)
\hat R(\alpha,\beta,\gamma)
\end{aligned}
$$
で表され、特に$S=0$への射影演算子は
$$
\begin{aligned}
\hat P^0
=&\frac1{8\pi^2}
\int_0^{2\pi}d\alpha
\int_0^\pi d\beta\,\sin\beta\times\int_0^{2\pi}d\gamma\,
\hat R(\alpha,\beta,\gamma)
\end{aligned}
$$
である。$\hat P^0$の期待値について、$\hat S^z$に対してUHF波動関数は固有値として0を取るため、スピン回転演算子$\hat R_y(\beta)=e^{-i\beta\hat S^y}$に対しては固有値1を取る。よって、$\alpha,\gamma$の積分が計算でき、
$$
\langle\Phi|\hat P^0|\Phi\rangle
=
\frac12
\int_0^\pi
\sin\beta\,
\langle\Phi|\hat R_y(\beta)|\Phi\rangle
\,d\beta
$$
と書ける。スピン射影後において、任意の演算子$\hat O$の行列要素は、交換関係$[\hat O,\hat S^z]$が0であるとき
$$
\langle\Phi|\hat O\hat P^0|\Phi\rangle
=
\frac12
\int_0^\pi
\sin\beta\,
\langle\Phi|\hat O\hat R_y(\beta)|\Phi\rangle
\,d\beta
$$
と書ける。

## 異なるスレーター行列式同士の行列要素

任意の演算子$\hat X$についてスピン回転との交換関係が
$$
[\hat X,\hat S_\mu]=0
\qquad
(\mu=x,y,z)
$$
であるようなものを考える。この演算子の行列要素について、全スピン量子数$S$で分割すると
$$
\langle\Phi|\hat X|\Phi\rangle
=
\sum_{S=0}^{S_{\max}}
\langle\Phi_{S,0}|
\hat X
|\Phi_{S,0}\rangle
$$
と書ける。

また、y軸でスピン回転させたスレーター行列式について以下のように定義する。
$$
X(\beta)
\equiv
\langle\Phi|
\hat X\hat R(\beta)
|\Phi\rangle
$$
Legendre多項式を用いて、
$$
X(\beta)
=
\sum_{S=0}^{S_{\max}}
X_SP_S(\cos\beta)\\\\

\begin{aligned}
X_S&=\bra{\Phi}(\hat P^S)^\dagger\hat X\hat P^S\ket{\Phi}\\

&=\bra{\Phi}\hat X\hat P^S\ket{\Phi}
\end{aligned}
$$
と表現できる。

## 多電子波動関数
スピン射影後の多電子波動関数は
$$
|\Psi_0[\Phi]\rangle
=
\frac{\hat P^0|\Phi\rangle}
{\sqrt{\langle\Phi|\hat P^0|\Phi\rangle}}
$$
である。

## エネルギー
Hubbardハミルトニアンがスピン射影演算子との交換関係
$$
[\hat H,\hat P^0]=0
$$
が成り立つ。よって、射影後のエネルギーは
$$
\begin{aligned}
E_0[\Phi]
&=
\langle\Psi_0[\Phi]|\hat H|\Psi_0[\Phi]\rangle\\
&=
\frac{
\langle\Phi|(\hat P^0)^\dagger\hat H\hat P^0|\Phi\rangle
}{
\langle\Phi|(\hat P^0)^\dagger\hat P^0|\Phi\rangle
}\\
&=
\frac{
\langle\Phi|\hat H\hat P^0|\Phi\rangle
}{
\langle\Phi|\hat P^0|\Phi\rangle
}
\end{aligned}
$$
と書ける。
# PAVとVAPの違い
## PAV

PAVでは変分原理
$$
\delta E_{\mathrm{UHF}}[\Phi]
=
\delta
\frac{\langle\Phi|\hat H|\Phi\rangle}
{\langle\Phi|\Phi\rangle}
=0
$$
に基づき、
$$
|\Phi_{\mathrm{UHF}}\rangle
=
\underset{\Phi}{\operatorname{argmin}}\,
E_{\mathrm{UHF}}[\Phi]
$$
という最適化問題を解く。その後得られたスレーター行列式に対してスピン射影を行い、それを用いてエネルギーを計算する。
$$
E_{\mathrm{PAV}}
=
\frac{
\langle\Phi_{\mathrm{UHF}}|\hat H\hat P^0
|\Phi_{\mathrm{UHF}}\rangle
}{
\langle\Phi_{\mathrm{UHF}}|\hat P^0
|\Phi_{\mathrm{UHF}}\rangle
}
$$
## VAP
VAPでは先に射影後のエネルギー汎関数を考える。
$$
\delta E_0[\Phi]
=
\delta
\left(
\frac{\langle\Phi|\hat H\hat P^0|\Phi\rangle}
{\langle\Phi|\hat P^0|\Phi\rangle}
\right)
=0

$$
それに対して最適化問題を解く。
$$
|\Phi_{\mathrm{VAP}}\rangle
=
\underset{\Phi}{\operatorname{argmin}}\,
E_0[\Phi]
$$
そこで得たスレーター行列式を用いてエネルギーを計算する。
$$
E_{\mathrm{VAP}}
=
\frac{
\langle\Phi_{\mathrm{VAP}}|\hat H\hat P^0
|\Phi_{\mathrm{VAP}}\rangle
}{
\langle\Phi_{\mathrm{VAP}}|\hat P^0
|\Phi_{\mathrm{VAP}}\rangle
}
$$

VAPはスピン対称性を回復させてから最適化させるため、PAVに比べてより低いエネルギーまで落ちる可能性がある。その関係性は
$$
E_{\mathrm{exact}}^{S=0}
\leq E_{\mathrm{VAP}}
\leq E_{\mathrm{PAV}}
$$
であることが知られている。

# スピン射影エネルギー汎関数
スピン射影エネルギー汎関数の形は、PAVで導出した式
$$
E_0[\Phi]
=
\frac{
\displaystyle\int_0^\pi
\sin\beta\,
\langle\Phi|\hat H\hat R(\beta)|\Phi\rangle
\,d\beta
}{
\displaystyle\int_0^\pi
\sin\beta\,
\langle\Phi|\hat R(\beta)|\Phi\rangle
\,d\beta
}
$$
である。ノルム核(重なり核)を$\mathcal{N}(\beta)$、ハミルトニアン核$\mathcal{H}(\beta)$、規格化ハミルトニアン核$\mathcal{h}(\beta)$とすると、
$$
E^0[\Phi]
=
\frac{
\displaystyle\int_0^\pi
\sin\beta\,
\mathcal N(\beta)\mathcal h(\beta)\,d\beta
}{
\displaystyle\int_0^\pi
\sin\beta\,\mathcal N(\beta)\,d\beta
}
$$
と書ける。ここで、スレーター行列式$\ket{\Phi}$の構築には全占有軌道行列$C$が用いられているため、最適化問題はエネルギーを最小化する$C$を求める最適化問題となる。
$$
E^0[C]
=
\frac{
\displaystyle\int_0^\pi
\sin\beta\,
\mathcal N(\beta)\mathcal h(\beta)\,d\beta
}{
\displaystyle\int_0^\pi
\sin\beta\,\mathcal N(\beta)\,d\beta
}
$$
# 計算手法

計算方法として、

1. 連立一次方程式(逆行列によるスピン成分の抽出)
2. 数値積分(Gauss-Legendre求積法)

の2通りで計算を行うことを考える。
1.は論文(2004,tomita)や`QMtext20210519.pdf`で用いられている。
## 連立一次方程式

任意のスピン回転不変な演算子の行列表示を考えるとこのように書ける。
$$
\langle\Phi|\hat X|\Phi\rangle
=
\sum_{S=0}^{S_{\max}}
\langle\Phi_{S,0}|
\hat X
|\Phi_{S,0}\rangle
$$
和を展開すると、
$$
\langle\Phi|\hat X|\Phi\rangle
=
X_0+X_1+\cdots+X_{S_{\max}}
$$
と書くことができる。目的は$X_0$を求めることであるが、未知数$S_{\mathrm{max}+1}$に対して方程式はであるため解くことができない。

そこで、スピン回転を用いて新たに方程式を作る。それが、以下の式である。
$$
X(\beta)
=
\sum_{S=0}^{S_{\max}}
X_SP_S(\cos\beta)\\\\
$$
これを方程式として、連立一次方程式を行列表示する。$S_{\mathrm{max}+1}$個の回転角$\beta_i$を用意すると、$x_i=\cos\beta_i$として、
$$
\begin{pmatrix}
X(\beta_1)\\
X(\beta_2)\\
\vdots\\
X(\beta_{S_{\max}+1})
\end{pmatrix}
=
\begin{pmatrix}
P_0(x_1)&P_1(x_1)&\cdots&P_{S_{\max}}(x_1)\\
P_0(x_2)&P_1(x_2)&\cdots&P_{S_{\max}}(x_2)\\
\vdots&\vdots&\ddots&\vdots\\
P_0(x_{S_{\max}+1})&\cdots&\cdots&P_{S_{\max}}(x_{S_{\max}+1})
\end{pmatrix}
\begin{pmatrix}
X_0\\
X_1\\
\vdots\\
X_{S_{\max}}
\end{pmatrix}
$$
と書くことができる。
$$
\begin{aligned}
G_{iS}&=P_S(x_i)\\
(\boldsymbol X)_S&=X_S\\
(\boldsymbol Y)_i&=X(\beta_i)
\end{aligned}
$$
としてまとめると、
$$
\boldsymbol{Y}=\boldsymbol{G}\boldsymbol{X}
$$
と書くことができる。ここで、$\boldsymbol{G}$は異なる$x_i$を用いれば正則である。よって、
$$
\boldsymbol{X}=\boldsymbol{G}^{-1}\boldsymbol{Y}
$$
となる。これにより、各全スピン量子数$S$の行列要素を得ることができる。

現状は全スピン成分を同時に求めている。50電子系であれば26個の回転角$\beta_i$について計算しなければならない。今回抽出したいのは$S=0$であるため、必要なところだけを選別する。

### 方程式の削減
行列$\boldsymbol{G}$を分解してみる。
ここで $G$ を以下のように分割する。
$$
\boldsymbol{G}=
\begin{pmatrix}
\boldsymbol{G}_1&\boldsymbol{G}_2\\
\boldsymbol{G}_3&\boldsymbol{G}_4
\end{pmatrix}
$$

$\boldsymbol{G}_1,\boldsymbol{G}_2$に注目すると、
$$
\boldsymbol{G}_1=
\begin{pmatrix}
P_0(x_1)&\cdots&P_{r-1}(x_1)\\
P_0(x_2)&\cdots&P_{r-1}(x_2)\\
\vdots&\ddots&\vdots\\
P_0(x_r)&\cdots&P_{r-1}(x_r)
\end{pmatrix}
$$

$$
\boldsymbol{G}_2=
\begin{pmatrix}
P_r(x_1)&\cdots&P_{S_{\max}}(x_1)\\
P_r(x_2)&\cdots&P_{S_{\max}}(x_2)\\
\vdots&\ddots&\vdots\\
P_r(x_r)&\cdots&P_{S_{\max}}(x_r)
\end{pmatrix}
$$

である。

それぞれの次元は、
$$
\begin{aligned}
\boldsymbol{G}_1&\in\mathbb R^{r\times r}\\
\boldsymbol{G}_2&\in\mathbb R^{r\times(S_{\max}+1-r)}
\end{aligned}
$$

となる。

同様に$\boldsymbol{Y,X}$を分割する。
$$
\boldsymbol X^{(1)}
=
\begin{pmatrix}
X_0\\
X_1\\
\vdots\\
X_{r-1}
\end{pmatrix},
\qquad
\boldsymbol X^{(2)}
=
\begin{pmatrix}
X_r\\
X_{r+1}\\
\vdots\\
X_{S_{\max}}
\end{pmatrix}\\\\
$$
また、
$$
\boldsymbol{Y}=
\begin{pmatrix}
\boldsymbol{Y}^{(1)}\\
\boldsymbol{Y}^{(2)}
\end{pmatrix}
\\\\
\boldsymbol{Y}^{(1)}
=
\begin{pmatrix}
X(\beta_1)\\
X(\beta_2)\\
\vdots\\
X(\beta_{r})
\end{pmatrix}\\\\
\boldsymbol{Y}^{(2)}
=
\begin{pmatrix}
X(\beta_{r+1})\\
X(\beta_{r+2})\\
\vdots\\
X(\beta_{S_{\mathrm{max}+1}})
\end{pmatrix}
$$
すると線形性から、
$$
\boldsymbol Y^{(1)}
=\boldsymbol{G}_1\boldsymbol X^{(1)}
+
\boldsymbol{G}_2\boldsymbol X^{(2)}
$$

と書くことができる。両辺に$\boldsymbol{G_1}^{-1}$を掛けると
$$
\boldsymbol{G}_1^{-1}\boldsymbol Y^{(1)}
=
\boldsymbol X^{(1)}
+
\boldsymbol{G}_1^{-1}\boldsymbol{G}_2\boldsymbol X^{(2)}
$$
と書くことができ、移項して、
$$
\boldsymbol X^{(1)}
=
\boldsymbol{G}_1^{-1}\boldsymbol Y^{(1)}
-
\boldsymbol{G}_1^{-1}G_2\boldsymbol X^{(2)}
$$
となる。$\boldsymbol{X_0}$だけを知りたいので、第1成分のみ計算すればよい。
$$
X_0={}
\sum_{i=1}^{r}
(\boldsymbol{G}_1^{-1})_{0i}X(\beta_i)
-
\sum_{j=r}^{S_{\max}}
(\boldsymbol{G}_1^{-1}\boldsymbol{G}_2)_{0j}X_j
$$
となる。仮に、
$$
(\boldsymbol{G}_1^{-1}\boldsymbol{G}_2)_{0j}=0\quad(j=r,\cdots,S_{\mathrm{max}})
$$
が成り立てば、第2項は消去でき、
$$
X_0=
\sum_{i=1}^{r}
(G_1^{-1})_{0i}X(\beta_i)
$$
となる。

### 第2項は消えるか

ここでは証明の過程のみ説明する。

$r$ 次のLegendre多項式について、
$$
P_r(x_i)=0
\qquad(i=1,\ldots,r)
$$
を満たす $r$ 個の零点を $x_i$ とする。

この零点から回転角を、
$$
\beta_i=\arccos x_i
$$
によって決定する。

 $j\geq r$ のLegendre多項式 $P_j(x)$ を $P_r(x)$ で割ることを考える。
 
 すると、消去したい$\boldsymbol{G}_1^{-1}\boldsymbol{G}_2$の一行目は多項式の剰余をLegendre多項式で展開したときの $P_0(x)$ の係数に一致する。
 
 次にLegendre多項式の三項間漸化式を用いる。$m$を$1\leq m \leq r$とするとき、$P_{r+m}(x_i)$について下から考えていくと、数学的帰納法より
$$
P_{r+m}(x_i)
=
\sum_{k=r-m}^{r-1}
a_{k,r+m}P_k(x_i)
$$
このような関係が得られる。これにより、
$$
\begin{array}{c|c}
\text{元の次数}&\text{剰余に現れ得る最低次数}\\
\hline
r+1&r-1\\
r+2&r-2\\
r+3&r-3\\
\vdots&\vdots\\
2r-1&1\\
2r&0
\end{array}
$$
という関係が分かる。$P_0(x_i)$が項として現れるのは$m=r$のときである。。よって、$j=r+m$として表現すると、
$$
a_{0j}=0\quad(r\leq j\leq 2r-1)
$$
であるため、
$$
(G_1^{-1}G_2)_{0j}=0
\qquad(r\leq j\leq 2r-1)
$$
であることが証明された。

### どこまで減るか
$$
X_0={}
\sum_{i=1}^{r}
(\boldsymbol{G}_1^{-1})_{0i}X(\beta_i)
-
\sum_{j=r}^{S_{\max}}
(\boldsymbol{G}_1^{-1}\boldsymbol{G}_2)_{0j}X_j
$$
第2項について、先ほどの証明により、$r\leq j \leq 2r-1$のとき0であることが分かった。つまり、$r\leq j\leq S_{\mathrm{max}}$が$r\leq j \leq 2r-1$の中に納まっていなければならない。よって、
$$
S_{\max}\leq 2r-1
$$

であればよい。$r$について変形すると、
$$
r\geq\frac{S_{\max}+1}{2}
$$
である。よって、採用する回転角の最小個数は
$$
r=
\left\lceil
\frac{S_{\max}+1}{2}
\right\rceil
$$
となる。50サイトで考えると、本来は26個の回転角について計算する必要があったが、13個まで減らすことができた。

ここで、逆行列の第1行をスピン射影係数として新たに定義する。
$$
w_i\equiv(G_1^{-1})_{0i}
$$
すると、
$$X_0=
\sum_{i=1}^{r}w_iX(\beta_i)
$$
という簡単な式で書ける。

### 射影エネルギーの離散化
$$
E_0
=
\frac{
\langle\Phi_{0,0}|
\hat H
|\Phi_{0,0}\rangle
}{
\langle\Phi_{0,0}|\Phi_{0,0}\rangle
}
$$
について、
$$
\mathcal N_0
=
\langle\Phi_{0,0}|\Phi_{0,0}\rangle\\\\

\mathcal H_0=
\langle\Phi_{0,0}|
\hat H
|\Phi_{0,0}\rangle
$$
とすると、
$$
E_0[C]
=
\frac{
\displaystyle\sum_{i=1}^{r}
w_i\mathcal N(\beta_i)h(\beta_i)
}{
\displaystyle\sum_{i=1}^{r}
w_i\mathcal N(\beta_i)
}
$$
である。

## 数値積分

数値積分での射影エネルギーの離散化式については、前回の式を流用すると([[completed_spin_projection_PAV|PAV]])、
$$
E_0[C]
=
\frac{
\displaystyle\sum_{i=1}^{r}
w_i\mathcal N(\beta_i)h(\beta_i)
}{
\displaystyle\sum_{i=1}^{r}
w_i\mathcal N(\beta_i)
}
$$
である。ここで重み$w_i$は、Legendre多項式を用いて表現する場合、
$$
w_{i}=\frac{2}{(1-x_{i}^{2})[P_{r}^{\prime }(x_{i})]^{2}}
$$
と書ける。ただし、$x_i$はLegendre多項式$P_r(x_i)$の零点である。

## 二つの違い

連立一次方程式による離散化の式と数値積分による離散化の式と一致している。事実、Igawa(1995)より、p240の右段最初に「本質的にGauss-jacobi求積法と等価である」とあった。

ただし、係数$w$について、数値積分での係数は実際には1/2されている。エネルギーの計算においては約分されるが、ノルム核などを単体で計算する場合は結果に違いが現れるため、注意する必要がある。

Igawa(1995)では、従来の複雑な解析的な式の導出を回避する、というような記述があった(p240)。その式は
$$
F_k=
\frac{2k+1}{2}
\int_0^\pi
\phi_k(\cos\beta)F(\beta)\sin\beta\,d\beta
$$
である。従来の研究では$F(\beta)$に相当する行列要素の式を導出後、$\beta$について積分していて、それはEHF(Extended Hartree-Fock)法でさえ相当に複雑であると述べている。

なぜ連立一次方程式で計算したか、Gauss-Jacobi求積法と本質的に等価であることは述べているが、等価であるとした上でなぜ連立一次方程式の手法を用いたかの記述は確認できなかった。

### 条件数

ここでは連立一次方程式の手法では係数$w$が逆行列の第1行の成分であるため、計算の安定性について考える。

条件数は
$$
\kappa (A)=\|{}A\|{}\cdot \|{}A^{-1}\|{}
$$
このように定義される。ここで$\|\cdot\|$は行列ノルムであり、ここでは2-ノルム$\|\cdot\|_2$を用いる。これは
$$
\boldsymbol{A}\boldsymbol{x} = \boldsymbol{b}
$$
を解くときの数値計算の安定性の評価法の一つである。$\boldsymbol{A},\boldsymbol{b}$の数値的な変化に対して解ベクトル$\boldsymbol{x}$がどれほど変化するかの指標を与える。

実際に今回扱う係数$w$について、以下のような関係が成り立つ。
$$
\sum_{i=1}^r w_i P_S(x_i) = \delta_{S0} \quad (0 \le S \le r-1)
$$
これを行列表示すると、$(G_1)_{i,k} = P_k(x_i)$の転置行列$\boldsymbol{G}^T$を用いて、
$$
G_1^T \boldsymbol{w} = \begin{pmatrix} 1 \\ 0 \\ \vdots \\ 0 \end{pmatrix}
$$
である。$G_1^T$は
$$
\begin{pmatrix} P_0(x_1) & P_0(x_2) & \cdots & P_0(x_r) \\ P_1(x_1) & P_1(x_2) & \cdots & P_1(x_r) \\ P_2(x_1) & P_2(x_2) & \cdots & P_2(x_r) \\ \vdots & \vdots & \ddots & \vdots \\ P_{r-1}(x_1) & P_{r-1}(x_2) & \cdots & P_{r-1}(x_r) \end{pmatrix}
$$
である。

これは$\boldsymbol{A}\boldsymbol{x} = \boldsymbol{b}$の形になっていて、$\boldsymbol{x}=\boldsymbol{w}$である。よって係数$w$の安定性について評価できる。

調べた結果、この$G_1^T$は広義の多項式Vandermonde行列であることが分かった。そして、Legendre多項式のような直交多項式では多項式の零点を採用したとき条件数の悪化は非常に緩やかである。このため、倍精度浮動小数点数(FP64)での計算において逆行列の計算の丸め誤差の影響はほぼ無視できる。

実際に今回使用する $r=13$ の場合について条件数を計算すると、
$$
\kappa_2(G_1^{\mathsf T})\simeq6.17
$$

となった。倍精度浮動小数点数(FP64)の機械イプシロンは、
$$
\varepsilon_{\mathrm{mach}}
\simeq2.22\times10^{-16}
$$
であるため、
$$
\kappa_2(G_1^{\mathsf T})
\varepsilon_{\mathrm{mach}}
\simeq1.37\times10^{-15}
$$
となる。この結果は、この結果から、射影係数を求める連立一次方程式は良条件であり、倍精度浮動小数点演算における丸め誤差の増幅は十分に小さいと考えられる。
## 重なり行列の正則性
$$
B(\beta)=
\begin{pmatrix}
cI&-sA\\
sA^\dagger&cI
\end{pmatrix}
$$
と書ける。ただし、
$$
c=\cos\frac{\beta}{2},
\qquad
s=\sin\frac{\beta}{2},
\qquad
A=C_\uparrow^\dagger C_\downarrow
$$
である。$A$ の特異値を $\lambda_a$ とすると、
$$
\det B(\beta)
=
\prod_{a=1}^{N_e/2}
(c^2+s^2\lambda_a^2)
$$

が成立する。Gauss–Legendre求積法の節点は開区間 $(-1,1)$ に存在するため、
$$
0<\beta_k<\pi
$$
となり、$c>0$ である。
したがって、
$$
\det B(\beta_k)>0
$$
となる。

今回のように同一のUHF行列式とそのスピン回転状態の間で計算する限り、求積点上で $B$ が特異行列になることはない。

# 変分

変分記号$\delta$について、このような計算規則が考えられる。
$$
\delta(A+B)=\delta A+\delta B\\\\
\delta(cA)=c\,\delta A\\\\
\delta(uv)=u\,\delta v+v\,\delta u\\\\
\delta\left(\frac{d\phi}{dx}\right)
=
\frac{d(\delta\phi)}{dx}
$$

VAPでは、
$$
C_{\mathrm{VAP}}
=
\underset{C}{\arg\min}\,
E_0[C]
$$
を求める。ただし、規格化条件
$$
\begin{aligned}
C_\uparrow^\dagger C_\uparrow&=I\\
C_\downarrow^\dagger C_\downarrow&=I
\end{aligned}
$$
の下で
$$
\delta E_0[C]=0
$$
を満たす必要がある。

## 射影エネルギー汎関数の変分
射影エネルギー汎関数は
$$
E_0[C]=\frac{\mathcal H_0[C]}{\mathcal N_0[C]}
$$
であるため、これについて変分を考えると
$$
\begin{aligned}
\delta E_0
&=
\frac{
\mathcal N_0\delta\mathcal H_0
-
\mathcal H_0\delta\mathcal N_0
}{
\mathcal N_0^2
}\\
&=
\frac{
\delta\mathcal H_0
-
E_0\delta\mathcal N_0
}{
\mathcal N_0
}
\end{aligned}
$$
よって、
$$
\delta E_0
=
\frac{1}{\mathcal N_0}
\left(
\delta\mathcal H_0
-
E_0\delta\mathcal N_0
\right)
$$
と書ける。計算では離散化する必要がある。離散化で表現すると、
$$
\delta E_0
=
\frac{1}{\mathcal N_0}
\sum_{i=1}^{r}w_i
\left[
\delta\mathcal H(\beta_i)
-
E_0\delta\mathcal N(\beta_i)
\right]
$$
### ブラ側とケット側の分離

ブラケット記法を用いて、
$$
\delta E_0 = \frac{1}{\langle \Phi | \hat{P}^0 | \Phi \rangle} \left[ \langle \delta\Phi | (\hat{H} - E_0) \hat{P}^0 | \Phi \rangle + \langle \Phi | (\hat{H} - E_0) \hat{P}^0 | \delta\Phi \rangle \right]
$$
と書ける。また、ブラ側の変分 $\delta_{\text{bra}} E_0$ とケット側の変分 $\delta_{\text{ket}} E_0$ に分離すると
$$\delta_{\text{bra}} E_0 = \frac{\langle \delta\Phi | (\hat{H} - E_0) \hat{P}^0 | \Phi \rangle}{\langle \Phi | \hat{P}^0 | \Phi \rangle}
$$
エネルギー $E_0$ は物理量として常に実数なので、ケット側の変分はブラ側の変分の複素共役(エルミート共)となり、$z+z^*=2\mathrm{Re}[z]$であるため、全体の変分式は以下のように表現できる。
$$
\delta E_0 = \delta_{\text{bra}} E_0 + \delta_{\text{ket}} E_0 = 2 \, \text{Re} \left[ \frac{\langle \delta\Phi | (\hat{H} - E_0) \hat{P}^0 | \Phi \rangle}{\langle \Phi | \hat{P}^0 | \Phi \rangle} \right]
$$

## 各核の変分
まず表記を簡潔にするため表記を変える。
$$
\begin{aligned}
C_\beta&\equiv C(\beta)\\
B&\equiv B(\beta)\\
\rho&\equiv\rho(\beta)\\
\mathcal N&\equiv\mathcal N(\beta)\\
h&\equiv h(\beta)
\end{aligned}
$$
また、前述より$C,C^\dagger$の変分は$C^\dagger$についてのみ求めればよい。

## ノルム核(重なり核)の変分

重なり行列は
$$
B=C^\dagger C_\beta
$$
であるため、
$$
\delta B
=
(\delta C^\dagger)C_\beta
$$
である。Jacobiの公式より、
$$
\delta\det B
=
\det B\operatorname{Tr}
(B^{-1}\delta B)
$$
である。先ほどの$\delta B$とトレースの巡回性を用いて、
$$
\delta\det B
=
\det B
\operatorname{Tr}
[C_\beta B^{-1}\delta C^\dagger]
$$
である。$\mathcal N=\det B$なので、
$$
\delta\mathcal N
=
\mathcal N
\operatorname{Tr}
[C_\beta B^{-1}\delta C^\dagger]
$$
となる。

## 遷移密度行列の変分
$$
BB^{-1}=I
$$
の変分を考えると、
$$
(\delta B)B^{-1}
+
B(\delta B^{-1})
=0
$$
であるため、
$$
\delta B^{-1}
=
-B^{-1}(\delta C^\dagger)C_\beta B^{-1}
$$
である。
遷移密度行列は
$$
\rho=C_\beta B^{-1}C^\dagger
$$
で表されるのだった。これについて変分すると
$$
\delta\rho
=C_\beta(\delta B^{-1})C^\dagger
+
C_\beta B^{-1}\delta C^\dagger
$$
まとめると、
$$
\delta\rho
=
C_\beta B^{-1}
(\delta C^\dagger)
(I_{2L}-\rho)
$$
と書ける。

## 規格化ハミルトニアン核の変分
規格化ハミルトニアン核は
$$
h=
\operatorname{Tr}(\mathcal T\rho)
+
U\sum_i
\left(
\rho_{ii}^{\uparrow\uparrow}
\rho_{ii}^{\downarrow\downarrow}
-
\rho_{ii}^{\uparrow\downarrow}
\rho_{ii}^{\downarrow\uparrow}
\right)
$$
である。ここで、
$$
\mathcal{T}=
\begin{pmatrix}
T & 0\\
0 & T
\end{pmatrix}
$$
である。$T$はホッピング行列である。これを変分すると、
$$
\begin{aligned}
\delta h={}&
\operatorname{Tr}(\mathcal T\delta\rho)\\
&+U\sum_i\big[
\rho_{ii}^{\downarrow\downarrow}
\delta\rho_{ii}^{\uparrow\uparrow}+
\rho_{ii}^{\uparrow\uparrow}
\delta\rho_{ii}^{\downarrow\downarrow}\\
&\qquad-
\rho_{ii}^{\downarrow\uparrow}
\delta\rho_{ii}^{\uparrow\downarrow}-
\rho_{ii}^{\uparrow\downarrow}
\delta\rho_{ii}^{\downarrow\uparrow}
\big]
\end{aligned}
$$
である。ここで、
$$
\delta h(\beta)
=
\operatorname{Tr}
[F(\beta)\delta\rho(\beta)]
$$
というように定義する。$\delta \rho$を代入すると、$$
\delta h(\beta)
=
\operatorname{Tr}
[(I_{2L}-\rho)F(\beta)C_\beta B^{-1}
(\delta C^\dagger)
]
$$また、$F(\beta)$を遷移Fock行列と呼ぶことにする。各スピンブロックのサイト対角成分から構成する行列を
$$
D^{\sigma\tau}
=
\operatorname{diag}
\left(
\rho_{11}^{\sigma\tau},
\ldots,
\rho_{LL}^{\sigma\tau}
\right)
$$
というように定義すると、遷移Fock行列は、
$$
F(\beta)=
\begin{pmatrix}
T+UD^{\downarrow\downarrow}&
-UD^{\uparrow\downarrow}\\
-UD^{\downarrow\uparrow}&
T+UD^{\uparrow\uparrow}
\end{pmatrix}
$$
となる。

## ハミルトニアン核の変分
ハミルトニアン核は
$$
\mathcal H=\mathcal N h
$$
で表されるため、この変分は
$$
\delta\mathcal H
=
h\delta\mathcal N
+
\mathcal N\delta h
$$
である。よって、
$$
\begin{aligned}
\delta\mathcal H
={}&
h\mathcal N
\operatorname{Tr}
[C_\beta B^{-1}\delta C^\dagger]\\
&+
\mathcal N
\operatorname{Tr}
[(I-\rho)FC_\beta B^{-1}
\delta C^\dagger]
\end{aligned}
$$
整理すると、
$$
\delta\mathcal H
=
\mathcal N
\operatorname{Tr}
\left[
\left\{
(I-\rho)F+hI
\right\}
C_\beta B^{-1}
\delta C^\dagger
\right]
$$
である。

# 射影エネルギー汎関数の軌道勾配
各回転角について表記を簡潔にするため表記を変える。
$$
\begin{aligned}
C_k&\equiv C(\beta_k)\\
B_k&\equiv B(\beta_k)\\
\rho_k&\equiv\rho(\beta_k)\\
F_k&\equiv F(\beta_k)\\
h_k&\equiv h(\beta_k)\\
\mathcal N_k&\equiv\mathcal N(\beta_k)
\end{aligned}
$$
射影エネルギーの変分は
$$
\delta E_0
=
\frac{1}{\mathcal N_0}
\sum_{k=1}^{r}w_k
\left[
\delta\mathcal H(\beta_k)
-
E_0\delta\mathcal N(\beta_k)
\right]
$$
であった。これをこれまでの結果を代入すると
$$
\begin{aligned}
\delta_{\mathrm{bra}}E_0
={}&\frac{1}{\mathcal N_0}
\sum_{k=1}^{r}w_k\mathcal N_k\\
&\times\operatorname{Tr}
\left[
\left\{
(I-\rho_k)F_k+(h_k-E_0)I
\right\}
C_kB_k^{-1}\delta C^\dagger
\right]
\end{aligned}
$$
である。ここで今までの通り$C^\dagger$のみ変分を考えるため$\delta_{\mathrm{bra}}E_0$となる。

# 軌道勾配行列

$\delta_{\mathrm{bra}}E_0$について、多変数関数の全微分として以下のように記述する。
$$
\delta_{\mathrm{bra}} E_0 = \sum_{a=1}^{2L} \sum_{i=1}^{N_e} \frac{\partial E_0}{\partial (C^\dagger)_{ia}} \delta (C^\dagger)_{ia}
$$
これは、例えば2変数関数$f(x,y)$について全微分を考えると、
$$
\delta f=\frac{\partial f}{\partial x}\delta x+\frac{\partial f}{\partial y}\delta y
$$
と書けることに対応している。ここでトレースは以下のように表される。
$$
\operatorname{Tr}(X Y) = \sum_{a=1}^M \sum_{i=1}^N X_{ai} Y_{ia}
$$
よって、
$$
\operatorname{Tr}\left(\frac{\partial E_0}{\partial C^*} \delta C^\dagger\right) = \sum_{a=1}^{2L} \sum_{i=1}^{N_e} \frac{\partial E_0}{\partial (C^\dagger)_{ia}} (\delta C^\dagger)_{ia}
$$
である。

軌道勾配行列を$\Gamma$として以下のように定義する。
$$
\Gamma
\equiv
\frac{\partial E_0}{\partial C^*}
$$
これを用いると、行列形式では
$$
\delta_{\mathrm{bra}}E_0
=
\operatorname{Tr}
(\Gamma\delta C^\dagger)
$$
と表される。ここで$\Gamma$は
$$
\begin{aligned}
\Gamma
={}&
\frac{1}{\mathcal N_0}
\sum_{k=1}^{r}
w_k\mathcal N_k\\
&\times
\left[
(I_{2L}-\rho_k)F_k
+
(h_k-E_0)I_{2L}
\right]
C_kB_k^{-1}
\end{aligned}
$$
となる。次元は
$$
\Gamma\in\mathbb C^{2L\times N_e}
$$
である。ここで、
$$
\delta E_0 = \delta_{\text{bra}} E_0 + \delta_{\text{ket}} E_0 = 2 \, \text{Re} \left[ \frac{\langle \delta\Phi | (\hat{H} - E_0) \hat{P}^0 | \Phi \rangle}{\langle \Phi | \hat{P}^0 | \Phi \rangle} \right]
$$
であったため、
$$
\delta E_0
=
2\operatorname{Re}
\left[
\operatorname{Tr}
(\Gamma^\dagger\delta C)
\right]
$$
と書くことができる。途中までは$\delta C^\dagger$、つまりbra側の変分で進めてきたが、本来更新するのは$C$であるため、$\delta C$で表現する。$C^\dagger$で進めてきたのは$\Gamma$がそのまま表れるからである。

# 停留条件
元のスレーター行列は
$$
C=
\begin{pmatrix}
C_\uparrow&0\\
0&C_\downarrow
\end{pmatrix}
$$
である。よって、軌道変分も
$$
\delta C=
\begin{pmatrix}
\delta C_\uparrow&0\\
0&\delta C_\downarrow
\end{pmatrix}
$$
である。軌道勾配$\Gamma$をブロック分割すると、
$$
\Gamma=
\begin{pmatrix}
\Gamma_\uparrow&\Gamma_{\uparrow\downarrow}\\
\Gamma_{\downarrow\uparrow}&\Gamma_\downarrow
\end{pmatrix}
$$
である。すると、最適化に用いるブロックは$\Gamma_\uparrow,\Gamma_\downarrow$のふたつである

## 規格直交条件
占有軌道は
$$
C_\sigma^\dagger C_\sigma=I_{N_\sigma}
$$
を満たす必要がある。これをLagrangeの未定乗数行列$\Lambda_\sigma$を導入すると、
$$
\begin{aligned}
\mathcal L={}&E_0[C]\\
&-\sum_\sigma
\operatorname{Tr}
\left[
\Lambda_\sigma
(C_\sigma^\dagger C_\sigma-I)
\right]
\end{aligned}
$$
である。$C_\sigma^\dagger$について変分し、微分すると
$$
\frac{\partial\mathcal L}
{\partial C_\sigma^*}
=
\Gamma_\sigma-C_\sigma\Lambda_\sigma
=0
$$
となる。よって
$$
\Gamma_\sigma=C_\sigma\Lambda_\sigma
$$
である。両辺に$C_\sigma^\dagger$を掛けると
$$
\Lambda_\sigma
=
C_\sigma^\dagger\Gamma_\sigma
$$
なので、
$$
(I_L-C_\sigma C_\sigma^\dagger)
\Gamma_\sigma
=0
$$
これが停留条件である。
# 軌道更新
非占有軌道をまとめた行列を$C_{\sigma}^{\mathrm{vir}}$とすると、占有軌道と非占有軌道を合わせると
$$
\mathcal C_\sigma
=
\begin{pmatrix}
C_\sigma&C_\sigma^{\mathrm{vir}}
\end{pmatrix}
$$
であり、
$$
\mathcal C_\sigma^\dagger\mathcal C_\sigma=I_L
$$
を満たす。ここで、占有軌道と非占有軌道の混合を表す変分パラメータを、
$$
\kappa_\sigma
\in
\mathbb C^{(L-N_\sigma)\times N_\sigma}
$$
とする。反エルミート行列
$$
\mathcal K_\sigma=
\begin{pmatrix}
0&-\kappa_\sigma^\dagger\\
\kappa_\sigma&0
\end{pmatrix}
$$
を用いて、
$$
\mathcal C_\sigma^{\mathrm{new}}
=
\mathcal C_\sigma e^{\mathcal K_\sigma}
$$
と更新する。

$\mathcal K_\sigma^\dagger=-\mathcal K_\sigma$ であるため、$e^{\mathcal K_\sigma}$ はユニタリー行列となり、自動的に軌道の規格直交条件が保存される。微小変分の場合は、
$$
e^{\mathcal K_\sigma}
\approx I+\mathcal K_\sigma
$$
より、
$$
\boxed{
\delta C_\sigma
=
C_\sigma^{\mathrm{vir}}\kappa_\sigma
}
$$
となる。これらはThoulessの定理により、裏付けされる。

# 軌道回転パラメータに対する勾配
$$
\delta C_\sigma
=
C_\sigma^{\mathrm{vir}}\kappa_\sigma
$$
を代入すると
$$
\delta E_0
=
2\operatorname{Re}
\sum_\sigma
\operatorname{Tr}
\left[
\Gamma_\sigma^\dagger
C_\sigma^{\mathrm{vir}}
\kappa_\sigma
\right]
$$
である。
$$
g_\sigma
=
(C_\sigma^{\mathrm{vir}})^\dagger
\Gamma_\sigma
$$
という風に定義すると、
$$
\delta E_0
=
2\operatorname{Re}
\sum_\sigma
\operatorname{Tr}
(g_\sigma^\dagger\kappa_\sigma)
$$
と表され、停留条件は
$$
g_\uparrow=0,
\qquad
g_\downarrow=0
$$
である。既に規格直交条件は組み込まれているためLegrangeの未定乗数法は用いなくてよい。

# 例：最急降下法による更新
エネルギーを低下させるには、勾配と反対方向に軌道を回転させればよいため、
$$
\kappa_\sigma=-\eta g_\sigma
$$
とする。$\eta>0$は更新幅を決定するパラメータである。このとき、
$$
\begin{aligned}
\delta E_0
&=
-2\eta
\sum_\sigma
\operatorname{Tr}
(g_\sigma^\dagger g_\sigma)\\
&=
-2\eta
\sum_\sigma\|g_\sigma\|_F^2
\end{aligned}
$$
であるため、勾配が非零であり、更新幅 $\eta>0$ が十分に小さければエネルギーが減少する。

最急降下法以外にも、共役勾配法、BFGS法、L-BFGS法といった最適化手法を採用できる。

実際に収束したかを判定するには、
$$
\max_{\sigma \in \{\uparrow, \downarrow\}} \|g_\sigma\|_F < \varepsilon
$$
を用いる。$\|\cdot\|_F$はFrobenius ノルムであり、全成分の二乗和の平方根として定義される。多次元空間におけるベクトルの絶対的な長さを表している。また、各スピンごとについて、maxを取ることで確実に収束基準に到達していることを保証する。

# 物理量

スピン回転に対して不変な演算子$\hat X$について、
$$
[\hat X,\hat S^\mu]=0\qquad(\mu=x,y,z)
$$
を満たすとする。その場合、射影後の期待値は、
$$
\braket{\hat X}_{S=0}
=
\frac{
\displaystyle\sum_{k=1}^{r}
w_k\bra{\Phi}\hat X\hat R(\beta_k)\ket{\Phi}
}{
\displaystyle\sum_{k=1}^{r}
w_k\mathcal N_k
}
$$
となる。ここで、
$$
X_k=\frac{\bra{\Phi}\hat X\hat R(\beta_k)\ket{\Phi}}{\mathcal N_k}
$$
とする。また、係数$p_k$として、
$$
p_k
\equiv
\frac{w_k\mathcal N_k}{\mathcal N_0}
=
\frac{w_k\det B_k}
{\displaystyle\sum_{l=1}^{r}w_l\det B_l}
$$
を定義する。すると、
$$
\braket{\hat X}_{S=0}=\sum_{k=1}^r p_k X_k
$$
## エネルギー
### 運動エネルギー
$$
E_{\mathrm{kin}}
=
\sum_{k=1}^{r}
p_k\operatorname{Tr}(\mathcal T\rho_k)
$$
### 相互作用エネルギー
$$
E_{\mathrm{int}}
=
U\sum_kp_k\sum_i
\big(
\rho_{k,ii}^{\uparrow\uparrow}
\rho_{k,ii}^{\downarrow\downarrow}
-
\rho_{k,ii}^{\uparrow\downarrow}
\rho_{k,ii}^{\downarrow\uparrow}
\big)
$$
### 全エネルギー
$$
E_{\mathrm{VAP}}
=
\sum_{k=1}^{r}p_k
\Bigg[
\operatorname{Tr}(\mathcal T\rho_k)
+
U\sum_i
\big(
\rho_{k,ii}^{\uparrow\uparrow}
\rho_{k,ii}^{\downarrow\downarrow}
-
\rho_{k,ii}^{\uparrow\downarrow}
\rho_{k,ii}^{\downarrow\uparrow}
\big)
\Bigg]
$$
## 全電子密度
$$
n_i
=
\sum_{k=1}^{r}
p_k
\left(
\rho_{k,ii}^{\uparrow\uparrow}
+
\rho_{k,ii}^{\downarrow\downarrow}
\right)
$$
## 二重占有率
$$
d_i
\equiv
\langle\Psi_0|
\hat n_{i\uparrow}\hat n_{i\downarrow}
|\Psi_0\rangle
$$
と定義する。
$$
\hat n_{i\uparrow}\hat n_{i\downarrow}
=
\frac12(\hat n_i^2-\hat n_i)
$$
より、
$$
d_i
=
\sum_{k=1}^{r}p_k
\big(
\rho_{k,ii}^{\uparrow\uparrow}
\rho_{k,ii}^{\downarrow\downarrow}
-
\rho_{k,ii}^{\uparrow\downarrow}
\rho_{k,ii}^{\downarrow\uparrow}
\big)
$$
となる。

## スピン相関関数
サイト$i$のスピン演算子は
$$
\hat{\boldsymbol S}_i
=
(\hat S_i^x,\hat S_i^y,\hat S_i^z)
$$
とすると、スピン相関関数は
$$
C_{ij}^{\mathrm{spin}}
=
\langle\Psi_0|
\hat{\boldsymbol S}_i\cdot
\hat{\boldsymbol S}_j
|\Psi_0\rangle
$$
と定義する。内積を展開すると
$$
\begin{aligned}
C_{ij}^{\mathrm{spin}}
={}&
\langle\hat S_i^x\hat S_j^x\rangle_{S=0}\\
&+
\langle\hat S_i^y\hat S_j^y\rangle_{S=0}\\
&+
\langle\hat S_i^z\hat S_j^z\rangle_{S=0}
\end{aligned}
$$
である。この演算子はスピンの絶対的な向きではなく、2つのスピンの相対的な向きを表すスピンスカラー演算子であるため、
$$
[\hat{\boldsymbol S}_i\cdot
\hat{\boldsymbol S}_j,\hat S_\mu]=0
$$
である。規格化されたスピン相関核を
$$
s_{ij,k}
\equiv
\frac{
\langle\Phi|
\hat{\boldsymbol S}_i\cdot
\hat{\boldsymbol S}_j
\hat R(\beta_k)|\Phi\rangle
}{
\mathcal N_k
}
$$
とする。また、サイト$i,j$に対応するスピン成分だけ取り出した2次元正方行列を
$$
\varrho_{k,ij}
=
\begin{pmatrix}
\rho_{k,ij}^{\uparrow\uparrow}&
\rho_{k,ij}^{\uparrow\downarrow}\\
\rho_{k,ij}^{\downarrow\uparrow}&
\rho_{k,ij}^{\downarrow\downarrow}
\end{pmatrix}
$$
と定義する。これを用いると、前回(PAV)の式変形を用いて、スピン相関核を
$$
\begin{aligned}
s_{ij,k}
=\frac14\Big[
&
2\operatorname{Tr}
(\varrho_{k,ii}\varrho_{k,jj})\\
&-
\operatorname{Tr}(\varrho_{k,ii})
\operatorname{Tr}(\varrho_{k,jj})\\
&-
2\operatorname{Tr}(\varrho_{k,ij})
\operatorname{Tr}(\varrho_{k,ji})\\
&+
\operatorname{Tr}
(\varrho_{k,ij}\varrho_{k,ji})\\
&+
3\delta_{ij}\operatorname{Tr}(\varrho_{k,ii})
\Big]
\end{aligned}
$$
と書ける。これより、射影後のスピン相関関数は
$$
C_{ij}^{\mathrm{spin}}
=
\sum_{k=1}^{r}p_ks_{ij,k}
$$
となる。

## 距離に関するスピン相関関数
サイト間距離を $l$ として、OBCの場合には、
$$
C^{\mathrm{spin}}(l)
=
\frac{1}{L-l}
\sum_{i=1}^{L-l}
C_{i,i+l}^{\mathrm{spin}}
$$
とする。

PBCの場合には、
$$
C^{\mathrm{spin}}(l)
=
\frac1L
\sum_{i=1}^{L}
C_{i,i+l}^{\mathrm{spin}}
$$
とする。ただし、サイト番号 $i+l$ は周期境界条件に従う。

## スレーター行列式における電子密度と局所磁化
論文(PRB...,tomita,2004)では、軌道最適化後の生成スレーター行列式についても電子密度とスピン密度を調べているので、同じく計算してみる。最適化された占有軌道行列を用いて、
$$
\begin{aligned}
n_i^{\mathrm{intrinsic}}
&=
(C_\uparrow C_\uparrow^\dagger)_{ii}
+
(C_\downarrow C_\downarrow^\dagger)_{ii}\\
m_i^{\mathrm{intrinsic}}
&=
(C_\uparrow C_\uparrow^\dagger)_{ii}
-
(C_\downarrow C_\downarrow^\dagger)_{ii}
\end{aligned}
$$
と書ける。