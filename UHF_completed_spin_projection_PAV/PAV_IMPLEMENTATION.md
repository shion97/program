# 完全スピン対称性射影の実装仕様

## 資料との照合

[理論資料](../../research_learnning/completed_spin_projection_PAV.md)と[実装計画](chatgpt-conversation://6b0cb953-1108-83e8-8f7b-e51297b225e1)を照合した。計画から取得できたのは第9節の実験2の途中までである。

| 計画の数式 | 資料との対応 |
| --- | --- |
| $C=\operatorname{diag}(C_\uparrow,C_\downarrow)$、$C^\dagger C=I$、$C(\beta)=R_y(\beta)C$ | ↑、↓の順に基底を並べる。回転行列の右上は $-\sin(\beta/2)I_L$、左下は $+\sin(\beta/2)I_L$ になる。 |
| $B=C^\dagger C(\beta)$、$\mathcal N=\det B$、$\rho=C(\beta)B^{-1}C^\dagger$ | 状態間密度行列の要素は $\rho_{pq}=\langle c_q^\dagger c_p\rangle_\beta$。逆行列の作用を連立方程式で求める計画と同値である。 |
| $\mathcal E_{\rm kin}$、$\mathcal E_{\rm int}$、$\mathcal H=\mathcal N\mathcal E$ | ホッピングの縮約は $\operatorname{Tr}(T\rho^{\sigma\sigma})$。相互作用には $-\rho^{\uparrow\downarrow}_{ii}\rho^{\downarrow\uparrow}_{ii}$ を含める。エネルギー内訳も資料の運動・相互作用核を個別に積分することで得られる。 |
| $x_k=\cos\beta_k$、$K_{\min}=\lceil(S_{\max}+1)/2\rceil$、$S_{\max}=\min(N_e/2,L-N_e/2)$ | 変数変換で積分測度は $dx$ になる。規格化した期待値の分子と分母では射影演算子の $1/2$ が相殺され、$p_0=\tfrac12\sum_k w_k\mathcal N(\beta_k)$ には残る。 |
| $n_i^{\rm PAV}$、$n_{i\uparrow}^{\rm PAV}=n_{i\downarrow}^{\rm PAV}=n_i^{\rm PAV}/2$、$m_i^{\rm PAV}=0$ | 電荷密度はスピン対角ブロックの対角要素を足して積分する。スピン別密度と局所磁化には一重項の回転対称性を使う。 |
| $\widetilde{\mathcal C}_{ij}$、$C_{ij}^{\rm PAV}$ | パウリ行列の完全性関係で簡略化した5項は、符号、係数、$D_{ij}$ と $D_{ji}$ の順序まで資料と一致する。対角成分には $3\delta_{ij}\operatorname{Tr}D_{ii}$ が入る。 |

## 資料に明記されていない計画上の追加事項

- 射影前のスピン汚染は $\langle\hat S^2\rangle_{\rm UHF}=N_e/2-\lVert C_\uparrow^\dagger C_\downarrow\rVert_F^2$ で評価する。$Q=C_\uparrow^\dagger C_\downarrow$ とおくと、資料のブロック行列式は $\det(\cos^2(\beta/2)I+\sin^2(\beta/2)Q^\dagger Q)$ に等しい。$\beta^2$ の係数は $-[N_e/2-\operatorname{Tr}(Q^\dagger Q)]/4$ になる。ノルム核の Legendre 展開でも $P_S(\cos\beta)=1-S(S+1)\beta^2/4+O(\beta^4)$ なので、両者を比較するとこの式を得る。
- 射影後の $\langle\hat S^2\rangle$ は $\hat{\boldsymbol S}=\sum_i\hat{\boldsymbol S}_i$ より $\sum_{ij}C_{ij}^{\rm PAV}$ として検算する。対角成分は $C_{ii}^{\rm PAV}=\tfrac34(n_i^{\rm PAV}-2\langle\hat n_{i\uparrow}\hat n_{i\downarrow}\rangle_{\rm PAV})$ を満たす。局所スピン二乗は単占有のとき $3/4$、空または二重占有のとき $0$ になるためである。射影前の相関には $\beta=0$ の核を用いる。
- Gauss–Legendre の節点と重みは Golub–Welsch 法で求める。対角成分がゼロ、非対角成分が $j/\sqrt{4j^2-1}$ の対称三重対角行列を対角化し、固有値を $x_k$、正規化固有ベクトルの第1成分の二乗の2倍を $w_k$ とする。任意の積分点数を指定でき、完全射影の条件を保つため $K<K_{\min}$ は入力エラーとする。
- 実行時は UHF の収束フラグと最終残差を確認する。積分点ごとに $\operatorname{cond}B$ と核を記録し、有限の正の射影ノルムを要求する。丸め誤差の判定には Float64 の機械イプシロンの平方根を用い、複素軌道の場合も期待値の虚部が丸め誤差の範囲であることを確認する。
- 電荷密度図は $n_i-1$ を用いる。`spin_correlation.png` は UHF・PAV を左右に、通常の $C_{ij}$ と交替相関 $(-1)^{i-j}C_{ij}$ を上下に配置し、4パネルで色の範囲をそろえる。最近接の $C_{i,i+1}$ と、基準サイト $i_0$ からの $C_{i_0,j}$ と $(-1)^{j-i_0}C_{i_0,j}$ も図に出力する。PBC の最近接には $C_{L,1}$ を含める。交替相関の符号には、サイト番号の差を使う。
- 反強磁性解を AFM、ドメインウォール解を DW とし、$\Delta E_{\rm DW}^{X}=E_{\rm DW}^{X}-E_{\rm AFM}^{X}$（$X=\mathrm{UHF},\mathrm{PAV}$）と、各状態の $\Delta E_{\rm proj}=E_{\rm PAV}-E_{\rm UHF}$ を計算する。すると $\Delta E_{\rm DW}^{\rm PAV}-\Delta E_{\rm DW}^{\rm UHF}=\Delta E_{\rm proj,DW}-\Delta E_{\rm proj,AFM}$ となる。
- 結果は UHF と同じ実行ディレクトリの <code>PAV/</code> に出力する。PAV の密度、積分核、UHF・PAV のスピン相関は CSV に保存する。エネルギーは `pav_results.txt` に集計し、各成分の射影差 $E_{\rm kin,PAV}-E_{\rm kin,UHF}$、$E_{\rm int,PAV}-E_{\rm int,UHF}$ を `delta_E_kin_projection`、`delta_E_int_projection` として記録する。エネルギー比較図 `energy_comparison.png` は生成しない。軌道エネルギーは UHF の出力を参照する。過去の計算結果を保護するため、PAV 実行では未使用の実行ディレクトリを指定する。
- `double_occupancy.csv` に、各サイトの二重占有率 $\langle\hat n_{i\uparrow}\hat n_{i\downarrow}\rangle$ を UHF・PAV の両方について保存する。UHF ではスピン別密度の積を使う。PAV では相互作用核と同じサイト別の Wick 縮約を射影積分し、ノルム積分で割る。このため $U=0$ でも二重占有率を計算できる。
- 射影に使った UHF の占有軌道行列 $C_\uparrow, C_\downarrow$ を `occupied_orbitals_up.csv`、`occupied_orbitals_down.csv` に保存する。行をサイト、`orbital_1` 以降の列を占有軌道とする。
- 小規模系の検証では、同一の UHF 型スレーター行列式を多電子 Fock 基底に展開し、$\hat S^2$ の零固有空間への射影と比較する。50サイトの条件では $K_{\min}=13$ となり、計画の13・20・32点は同じ入力に対して指定できる。

## 実行

UHF の結果ファイル `uhf_results.txt` の `delta_E`、`delta_E_kin`、`delta_E_int` は、`boundary` に対応する位相欠陥なしの UHF 参照値を各エネルギーから引いた値である。PBC と OBC の固定参照値は $L=50$、$t=1$、$U=4$、$N_\uparrow=N_\downarrow=25$ の比較用である。

系の設定と出力先は [uhf.jl](uhf.jl)、積分点数、手動初期密度の反転区間、基準サイトは [pav.jl](pav.jl) で指定する。反転区間を省略すると既存の反強磁性初期密度を用いる。各設定で <code>julia pav.jl</code> を実行する。収束済み UHF の占有軌道から射影だけを計算する呼び出し口は <code>solve_pav</code> である。<code>pav_main</code> が返す2ケースを <code>compare_pav_cases(afm, dw)</code> に渡すとエネルギー差が得られる。

### Windows での実行と検証

このディレクトリで PowerShell を開く。`julia --version` が成功する場合は `$juliaExe = (Get-Command julia -ErrorAction Stop).Source` で実行ファイルを取得する。WindowsApps のエイリアスを起動できない場合は、Juliaup が管理する実行ファイルを探す。以下は Julia 1.13.3 を選ぶ例で、別のバージョンを使う場合は `$juliaVersion` を変更する。

```powershell
Get-ChildItem -Path "$HOME/.julia/juliaup/*/bin/julia.exe" |
    Select-Object -ExpandProperty FullName

$juliaVersion = '1.13.3'
$juliaExe = Get-ChildItem -Path "$HOME/.julia/juliaup/julia-$juliaVersion+*/bin/julia.exe" |
    Select-Object -First 1 -ExpandProperty FullName
& $juliaExe --version
```

Julia の環境には `Plots` が必要である。画面を開かずに PNG を保存するには、Julia の起動前に `GKSwstype` を設定する。この設定は現在の PowerShell セッション内で有効になる。

```powershell
$env:GKSwstype = '100'
& $juliaExe --startup-file=no -e 'using Plots'
```

PAV を実行するときは、`uhf.jl` の `result_dir_name` に未使用の名前を指定する。

```powershell
& $juliaExe --startup-file=no pav.jl
```

コードを検証するときは次のコマンドを実行する。テストは Fock 基底との比較、積分点数、CSV・PNG 出力、未収束時の動作を確認する。

```powershell
rtk proxy $juliaExe --startup-file=no --compiled-modules=existing --pkgimages=existing test/test_pav.jl
```

`--compiled-modules=existing --pkgimages=existing` は、既存キャッシュを使い、新規キャッシュの生成を避ける Julia 1.13.3 での実行オプションである。
