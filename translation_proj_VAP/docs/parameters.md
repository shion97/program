# 並進射影 VAP の実行と設定

このディレクトリで次のコマンドを実行すると、周期境界条件（PBC）の 4 サイト Hubbard 鎖を上下各 2 電子、運動量 $K=π$、$t=1$、$U=4$ で最適化する。

```powershell
julia --startup-file=no simulation.jl run01 lbfgs 2
```

[simulation.jl](../simulation.jl) の冒頭で `calculation_mode`（`:UHF`, `:PAV`, 既定 `:VAP`）、`momentum_number`、`vap_optimizer`、`initial_orbitals`、`orbital_input_dir`、`random_seed`、`output_root`、`VAP_SETTINGS` を編集する。CLI の位置引数は順に出力名（既定 `VAP_PBC_m2`）、最適化法、運動量量子数。省略時は設定値を使う。`translation_vap.jl` からも実行できる。`simulate` 単体では保存しない。

## 物理パラメータと初期軌道

Julia で次のように `simulate` にキーワード引数を渡す。例は 5 サイト、3 電子、$K=2π/5$ の計算。

```julia
include("translation_vap.jl")
using .TranslationVAP

result = simulate(nsites=5, nup=2, ndown=1, momentum=1,
                  hopping=1.0, interaction=4.0, orbital_source=:random, seed=1234)
@show result.status result.energy last(result.history)
```

| 引数 | 既定値 | 意味と範囲 |
| --- | --- | --- |
| `nsites` | `4` | サイト数 $L$。2 以上の整数。2 サイトでは結合は 1 本。 |
| `nup`, `ndown` | `N_up`, `N_down`（各 2） | スピン別電子数。各 0 以上 $L$ 以下の整数。上下を独立に指定できる。 |
| `momentum` | `momentum_number`（`L ÷ 2`） | 運動量量子数 $m$。整数で $0 ≤ m < L$。波数は $K=2πm/L$。 |
| `hopping` | `1.0` | ホッピング積分 $t$。実数。最近接行列要素は $-t$。 |
| `interaction` | `4.0` | オンサイト相互作用 $U$。実数。 |
| `orbital_source` | `:random` | 複素乱数行列の QR 分解で初期軌道を作る。`:uhf` では PBC の UHF 解を使う。 |
| `seed` | `1234` | `:random` で使う Xoshiro の乱数シード。 |
| `vap_settings` | `TranslationVAP.VAP_SETTINGS` | L-BFGS と直線探索の設定をまとめた名前付きタプル。 |

サイト数だけを上書きしても電子数と運動量は変わらない。`mode=:PAV` は軌道を固定して射影する。`orbital_source=:load_orbitals` は `orbital_directory` の上下の軌道 CSV を読む。`optimizer=:steepest_descent` では初期刻み幅 0.1 の最急降下法を使う。既定は `:lbfgs`。従来の `initial`, `settings` も使用できる。

### UHF 初期化と SCF

`orbital_source=:uhf` を指定すると、SCF の収束軌道を複素数に変換して初期射影に使う。`:random` では SCF を実行しない。

| uhf.jl の項目 | 既定値 | 設定方法 |
| --- | --- | --- |
| `t`, `U` | `1.0`, `4.0` | `simulate` と `project_translation` に共通の既定値。`hopping`, `interaction` を指定するとその値を使う。 |
| `initial_density_amplitude` | `0.2` | 初期密度の交互磁化を決める係数。0～0.5。上下各 2 電子の 4 サイト系では上向き密度が 0.4、0.6 と交互に並び、下向きは逆順になる。 |
| `mixing` | `0.25` | 次の入力密度に混ぜる出力密度の割合。0 より大きく 1 以下。 |
| `tol` | `1e-8` | 正の許容値。混合前の入力密度と出力密度の差の絶対値を全サイト・両スピンで比較し、最大値がこの値未満なら収束。 |
| `maxiter` | `10_000` | SCF の最大反復回数。1 以上の整数。VAP の反復上限とは独立。 |

[uhf.jl](../uhf.jl) の L, N_up, N_down, boundary が既定値。boundary_condition は射影時に "PBC" が必須で、UHF 単独なら "OBC" も使える。initial_mode, initial_density_amplitude, flip_sites, input_csv は density_mode, density_amplitude, flipped_sites, density_csv で上書きできる。:manual では連続区間（例 1:2）の上下密度を交換できる。:load は site,n_up,n_down のヘッダー付き CSV を読む。mixing, tol, maxiter は uhf_mixing, uhf_tol, uhf_maxiter で変更する。未収束なら :uhf_not_converged を返し、射影を行わない。

## 並進射影と VAP

並進射影ではサイト番号の増加方向への巡回シフト $r$ に位相 $e^{+iKr}$ を掛けて全サイトで平均する。スピン射影は行わない。[射影と勾配の計算式](translation_vap.md)も参照。

### L-BFGS と直線探索

`vap_settings` には下表の全項目を渡す。次の例では `merge` で勾配の許容値だけを変更し、ほかの項目と物理パラメータには既定値を使う。

```julia
vap_settings = merge(TranslationVAP.VAP_SETTINGS, (gradient_tol=1e-7,))
optimized = simulate(; vap_settings)
@show optimized.status last(optimized.history)
```

| 項目 | 既定値 | 意味と範囲 |
| --- | --- | --- |
| `gradient_tol` | `1e-8` | 正の許容値。勾配ノルムがこの値以下で収束。 |
| `maxiter` | `10_000` | VAP の最大反復回数。1 以上の整数。 |
| `memory` | `10` | L-BFGS が保持する採択した軌道回転と勾配差の組数の上限。1 以上の整数。 |
| `initial_step` | `1.0` | 各直線探索の初期ステップ幅。正の有限値。 |
| `min_step` | `1e-12` | 試行するステップ幅の下限。正で初期幅以下。 |
| `backtrack_factor` | `0.5` | 試行を棄却したときにステップ幅に掛ける係数。0 より大きく 1 未満。 |
| `armijo_constant` | `1e-4` | Armijo 条件の係数。0 より大きく 1 未満。 |

収束判定には上下スピンの軌道勾配 $G_\uparrow,G_\downarrow$ を使う。履歴の `gradient_norm` は $2\sqrt{\|G_\uparrow\|_F^2+\|G_\downarrow\|_F^2}$ で、$\|\cdot\|_F$ は Frobenius ノルムを表す。エネルギー差による収束判定は行わない。

初回は最急降下方向を使い、以後は L-BFGS の探索方向に沿って軌道を回転する。通常は Armijo 条件で採否を決める。予測した減少量と実際のエネルギー差の絶対値がともに丸め誤差の範囲内なら、勾配ノルムが減少した場合に限り採択する。

## 出力

CLI は `results_vault/出力名` に保存し、report.txt と出力先を表示する。収束時は 0、未収束時は 1 で終了する。Julia では `save_results("results_vault", result; name="run02")` を使う。既存フォルダは上書きしない。

- report.txt に設定、終了状態、段階別エネルギー、射影重み、実行環境とソースの SHA-256 を記録する。入力ファイルは inputs/ にコピーする。
- sites.csv、orbitals_up.csv、orbitals_down.csv と内因的磁化・交替磁化の PNG を保存する。軌道は複素数を各セルに記録する。CSV は UTF-8 BOM 付き。
- UHF 実行時は scf_history.csv、VAP 時は vap_history.csv とエネルギー・勾配・採択刻み幅（更新時）の PNG を保存する。
- 射影時は projection_weights.csv に並進量と複素係数の実部・虚部、spin_correlation.csv と PNG に距離別のスピン相関を保存する。

### `simulate` の戻り値

`config` に全設定、`uhf` と `projected` に各段階の結果を格納する。未実行の段階と VAP 以外の `history` は `nothing`。VAP では計算条件の 6 項目に加え、次の値を名前付きタプルで返す。採択した更新の履歴や軌道を調べる場合は Julia から `result = simulate()` のように呼び出す。

| 項目 | 内容 |
| --- | --- |
| `status` | 終了状態。下表を参照。 |
| `history` | 初期射影と採択した更新の履歴。各要素には反復番号 `iteration`、射影エネルギー `energy`、射影重み `weight`、勾配ノルム `gradient_norm`、採択刻み幅 `step` を記録する。棄却した試行点は含まない。 |
| `orbitals_up`, `orbitals_down` | 最終状態のスピン別の正規直交基底。各 $L\times L$ 行列の先頭に占有軌道、続いて非占有軌道を並べる。 |
| `energy`, `E_kin`, `E_int` | 射影後の全エネルギー、運動エネルギー、相互作用エネルギー。`energy = E_kin + E_int`。 |
| `weight` | 指定した運動量への射影重み。射影後の規格化前の状態のノルムの二乗。 |
| `gradient_up`, `gradient_down` | 各スピンの軌道勾配。電子数を $N_\sigma$ とすると $(L-N_\sigma)\times N_\sigma$ 行列で、行が非占有軌道、列が占有軌道に対応する。 |

| `status` | 終了条件 |
| --- | --- |
| `:uhf_not_converged` | SCF が反復上限に到達。 |
| `:converged` | UHF 単独の収束、PAV の評価完了、または VAP の初期状態または更新後の勾配ノルムが `gradient_tol` 以下。大域最小値に達したことは保証しない。 |
| `:max_iterations` | 収束せずに VAP の反復上限に到達。 |
| `:line_search_failed` | L-BFGS の補正対がない状態で、`min_step` 以上の刻み幅で採択できなかった。 |

補正対が残っている場合は、直線探索に失敗すると補正対を破棄し、次の反復で最急降下方向を試す。この場合、履歴の反復番号は連続しない。未収束でも、戻り値の軌道とエネルギーは最後に採択した状態を表す。更新がなければ初期状態を返す。

## 軌道を固定して射影する

`project_translation` は最適化を行わず、射影エネルギーとその内訳、射影重み、軌道勾配 `gradient_up`, `gradient_down` を返す。位置引数には上下の軌道基底と電子数を順に渡す。サイト数は上向き基底の行数から決まる。両基底とも $L\times L$ で、正規直交誤差 $\|C^\dagger C-I\|_F$ が `sqrt(eps(Float64))` 以下であることが必要。**この関数の momentum の既定値は 0** なので、最初の例の結果を再評価するときは同じ量子数を明示する。

```julia
projected = project_translation(result.orbitals_up, result.orbitals_down,
                                result.nup, result.ndown;
                                momentum=result.momentum, hopping=result.hopping,
                                interaction=result.interaction)
@assert projected.energy ≈ result.energy
```

射影重みが `sqrt(eps(Float64))` 以下の場合、単独評価と初期射影では `DomainError` が発生する。指定した運動量を保って再試行するには `orbital_source=:random` を使い、必要に応じて `seed` を変える。直線探索中はその試行点を棄却してステップ幅を縮める。

## 検証コマンド

プロジェクトルートで [テスト](../test/runtests.jl) を実行し、1 電子の分散と運動量の符号、粒子数が上下で異なる場合の複素軌道勾配、3 サイト 2 電子系の運動量別の厳密解との一致を確認する。

```powershell
julia --startup-file=no test/runtests.jl
```
