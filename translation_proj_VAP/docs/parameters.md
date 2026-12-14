# 並進射影 VAP の実行と設定

このディレクトリで次のコマンドを実行すると、周期境界条件（PBC）の 4 サイト Hubbard 鎖を上下各 2 電子、運動量 $K=π$、$t=1$、$U=4$ で最適化する。

```powershell
julia --startup-file=no translation_vap.jl
```

[translation_vap.jl](../translation_vap.jl) は計算条件、初期射影と最終反復の値、終了状態、エネルギーの内訳を標準出力に表示する。ファイルへの自動保存やコマンドライン引数による設定変更は行わない。スピン射影用の simulation.jl は[別の設定資料](spin_parameters.md)を参照。

## 計算条件を変更する

Julia で次のように `simulate` にキーワード引数を渡す。例は 5 サイト、3 電子、$K=2π/5$ の計算。

```julia
include("translation_vap.jl")
using .TranslationVAP

result = simulate(nsites=5, nup=2, ndown=1, momentum=1,
                  hopping=1.0, interaction=4.0, initial=:random, seed=1234)
@show result.status result.energy last(result.history)
```

| 引数 | 既定値 | 意味と範囲 |
| --- | --- | --- |
| `nsites` | `4` | サイト数 $L$。2 以上の整数。2 サイトでは結合は 1 本。 |
| `nup`, `ndown` | 各 `nsites ÷ 2` | スピン別電子数。各 0 以上 $L$ 以下の整数。上下を独立に指定できる。 |
| `momentum` | `nsites ÷ 2` | 運動量量子数 $m$。整数で $0 ≤ m < L$。波数は $K=2πm/L$。 |
| `hopping` | `1.0` | ホッピング積分 $t$。最近接行列要素は $-t$。 |
| `interaction` | `4.0` | オンサイト相互作用 $U$。 |
| `initial` | `:random` | 複素乱数行列の QR 分解で初期軌道を作る。`:uhf` では PBC の UHF 解を使う。 |
| `seed` | `1234` | `:random` で使う Xoshiro の乱数シード。 |
| `settings` | `TranslationVAP.VAP_SETTINGS` | L-BFGS と直線探索の設定をまとめた名前付きタプル。 |

奇数サイトでは既定の総電子数は $L-1$。例えば 5 サイトで半充填にするには `nup=3, ndown=2` と指定する。並進射影ではサイト番号の増加方向への巡回シフト $r$ に位相 $e^{+iKr}$ を掛けて全サイトで平均する。スピン射影は行わない。[射影と勾配の計算式](translation_vap.md)も参照。

### UHF 初期化

[hopping と相互作用の既定値を定義する uhf.jl](../uhf.jl) の `t`, `U` は両公開関数から参照される。一方、サイト数、電子数は上表の引数で決まり、境界条件は常に PBC となる。

`initial=:uhf` では交互磁化を持つ初期密度を生成する。uhf.jl の `initial_density_amplitude=0.2`（範囲 0～0.5）、密度混合率 `mixing=0.25`、密度残差の許容値 `tol=1e-8`、SCF の最大反復回数 `maxiter=10_000` を使う。SCF が未収束の場合は VAP 開始前に停止する。

## L-BFGS と直線探索

以下の例は、上の `include` と `using` を実行した後に、勾配の許容値だけを変更する。

```julia
settings = merge(TranslationVAP.VAP_SETTINGS, (gradient_tol=1e-7,))
optimized = simulate(; settings)
@show optimized.status last(optimized.history)
```

| 項目 | 既定値 | 意味と範囲 |
| --- | --- | --- |
| `gradient_tol` | `1e-8` | 正の許容値。勾配ノルムがこの値以下で収束。 |
| `maxiter` | `10_000` | VAP の最大反復回数。1 以上の整数。 |
| `memory` | `10` | L-BFGS が保持する補正対の最大数。1 以上の整数。 |
| `initial_step` | `1.0` | 各直線探索の初期ステップ幅。正の有限値。 |
| `min_step` | `1e-12` | 試行するステップ幅の下限。正で初期幅以下。 |
| `backtrack_factor` | `0.5` | 試行を棄却したときにステップ幅に掛ける係数。0 より大きく 1 未満。 |
| `armijo_constant` | `1e-4` | Armijo 条件の係数。0 より大きく 1 未満。 |

## 結果の読み方

- `status` は `:converged`（収束）、`:max_iterations`（反復上限）、`:line_search_failed`（直線探索失敗）のいずれか。収束しても大域最小値とは限らない。
- `history` は初期射影（反復 0）と採用した更新の記録。各要素は反復番号 `iteration`、射影エネルギー `energy`、射影重み `weight`、勾配ノルム `gradient_norm`、ステップ幅 `step` を持つ。
- 最終的な `energy` は運動エネルギー `E_kin` と相互作用エネルギー `E_int` の和。`orbitals_up`, `orbitals_down` は最終軌道の完全基底。

## 軌道を固定して射影する

`project_translation` は最適化を行わず、射影エネルギーとその内訳、射影重み、軌道勾配 `gradient_up`, `gradient_down` を返す。各スピンの基底は先頭の電子数分の列を占有軌道とする $L × L$ の正規直交行列。**この関数の momentum の既定値は 0** なので、最初の例の結果を再評価するときは同じ量子数を明示する。

```julia
projected = project_translation(result.orbitals_up, result.orbitals_down,
                                result.nup, result.ndown;
                                momentum=result.momentum, hopping=result.hopping,
                                interaction=result.interaction)
@assert projected.energy ≈ result.energy
```

射影重みが `sqrt(eps(Float64))` 以下の場合、単独評価と初期射影では `DomainError` が発生する。指定した運動量を保って再試行するには `initial=:random` を使い、必要に応じて `seed` を変える。直線探索中はその試行点を棄却してステップ幅を縮める。
