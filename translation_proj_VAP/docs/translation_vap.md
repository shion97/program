# 1次元 Hubbard 模型の並進射影 VAP

Julia で `julia translation_vap.jl` を実行する。旧 simulation.jl はスピン射影用。新しい入口では uhf.jl の hopping_matrix と UHF 初期化を使い、simulation.jl の軌道回転と L-BFGS を複素軌道用に適用する。既存の PBC の結合規約を使う（2サイトでは結合1本）。

```julia
include("translation_vap.jl")
using .TranslationVAP
result = simulate(nsites=5, nup=2, ndown=1, momentum=1, hopping=1.0, interaction=4.0)
result.history
```

momentum は整数 m、K=2πm/L。各列をサイト番号の増加方向に r だけ巡回シフトし、全 L 項を exp(+iKr)/L で足す。スピン回転は行わない。
project_translation(up, down, nup, ndown; momentum, hopping, interaction) には先頭が占有軌道の正規直交完全基底を渡す。

各スピンで X を占有軌道、Y を並進後の軌道とする。B=X†Y の行列式を n、D=Y adj(B) X† とおく。
運動エネルギー核は各 tr(TD) に逆スピンの n を掛けた和、相互作用核は U Σᵢ D↑ᵢᵢ D↓ᵢᵢ。射影後にのみノルムで割る。
B の特異値分解でブラとケットの占有基底を変換し、左右のユニタリ行列の行列式で位相を戻す。対角基底では余因子は特異値のうち1個を除いた積、その微分には2個を除いた積を使う。これはブラの1軌道を仮想軌道に置換した行列要素をまとめて求める方法で、零特異値でも除算しない。
軌道回転 Z に対し δE=2 Re Σσ tr(gσ† δZσ)。複素内積の実部を使い反エルミート生成子の指数関数で基底を更新する。

初期値は指定運動量の欠落を避けるため既定で複素乱数の QR 分解（seed=1234）。initial=:uhf で周期境界の UHF から開始する。UHF が未収束なら停止し、射影重みが √eps(Float64) 以下なら初期値を変更する。探索中の同様の試行点は棄却する。
simulate の既定例は L=4、上下各2電子、m=2、t=1、U=4。history は反復0の射影直後からの履歴。status が :converged なら勾配ノルムが既存設定の許容値を満たしたことを示す。局所停留点の場合もある。
検証は julia test/runtests.jl。3サイト上下各1電子では m=0 の相対座標の対称部分が [4 -2√2; -2√2 -2] となり、最低固有値は 1-√17。m=1 では運動エネルギーの下限 −1 に二重占有のない反対称状態が達する。
