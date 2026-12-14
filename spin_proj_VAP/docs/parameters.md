# シミュレーションの実行と設定

このフォルダをカレントディレクトリにして実行する。

```powershell
julia --startup-file=no simulation.jl <dir_name> <algorithm> <projection>
```

`<dir_name>`は生成物の保存先のディレクトリ名。省略すると`VAP_OBC`のように決定される。`<algorithm>`は勾配計算に用いる最適化手法であり、現在は`steepest_descent`(最急降下法)、もしくは`lbfgs`(L-BFGS)が選択できる。省略した場合はプログラム上で指定された手法が選択される。

第3引数には完全スピン射影の `full` または半スピン射影の `half` を指定する。半スピン射影の実行例は `julia --startup-file=no simulation.jl VAP_OBC_half lbfgs half`。省略時は `projection_type` の設定を使う。`simulate` からは `projection=:half` で指定できる。

物理パラメータと SCF の設定は [uhf.jl](../uhf.jl) の冒頭、射影・最適化・出力の設定は [simulation.jl](../simulation.jl) の冒頭で変更する。既定値は 50 サイト、半充填、OBC、$t=1,\ U=4$ の VAP 計算。[射影の計算ルーチン](../projection_kernels.jl) はこのディレクトリ内にあり、図の出力には Julia の `Plots` を使用する。

## 物理パラメータと UHF

| 項目 | 既定値 | 設定方法 |
| --- | --- | --- |
| `L` | `50` | サイト数。2 以上の整数。 |
| `t` | `1.0` | ホッピング積分。行列の最近接要素は $-t$。 |
| `U` | `4.0` | オンサイト相互作用。有限の実数。 |
| `N_up`, `N_down` | 各 `25` | スピン別電子数。各 0 以上 `L` 以下の整数。PAV・VAP では同数。 |
| `boundary` | `"OBC"` | `"OBC"` は開放境界、`"PBC"` は周期境界。 |
| `initial_mode` | `:manual` | `:manual` は交互磁化を持つ密度、`:load` は密度 CSV。 |
| `initial_density_amplitude` | `0.2` | `:manual` の初期交互磁化の振幅を決める係数。0～0.5。 |
| `flip_sites` | `nothing` | `:manual` で上下スピンの初期密度を入れ替える連続区間。例は `3:6`。反転後もスピン別電子数の合計を保つ区間を選ぶ。 |
| `input_csv` | `nothing` | `:load` のときに指定する初期密度 CSV のパス。ヘッダーは `site,n_up,n_down`。相対パスはカレントディレクトリを基準とする。 |
| `mixing` | `0.25` | 次の入力密度に混ぜる出力密度の割合。0 より大きく 1 以下。 |
| `tol` | `1e-8` | SCF の密度残差の許容値。 |
| `maxiter` | `10_000` | SCF の最大反復回数。 |

指定の位相欠陥なし UHF 参照値は、$L=50,\ t=1,\ U=4,\ N_\uparrow=N_\downarrow=25$ のとき境界条件に応じて選ぶ。`DEFECT_FREE_ENERGIES` はこの比較用の定数。

## スピン射影と VAP

| 項目 | 既定値 | 設定方法 |
| --- | --- | --- |
| `calculation_mode` | `:VAP` | `:UHF` は SCF、`:PAV` は初期軌道の射影、`:VAP` は射影エネルギーの変分最適化。 |
| `projection_type` | `:full` | `:full` は一重項への完全スピン射影。`:half` は β = 0, π を等重みで使う偶数スピン成分への半スピン射影。 |
| `projection_method` | `:linear_system` | 完全スピン射影の係数計算手法。`:linear_system` は連立一次方程式、`:quadrature` は Gauss–Legendre 求積。 |
| `projection_points` | `:auto` | `:auto` で完全射影に必要な最小節点数。これ以上の整数も指定できる。半スピン射影では方式と節点数の設定にかかわらず等重みの 2 点を使う。 |
| `vap_optimizer` | `:lbfgs` | `:lbfgs` は L-BFGS 法、`:steepest_descent` は最急降下法。コマンドラインでは `julia simulation.jl <name> steepest_descent` のように出力名の後に指定できる。 |
| `initial_orbitals` | `:uhf` | `:uhf` は UHF 収束軌道、`:random` は乱数直交軌道、`:load_orbitals` は軌道 CSV。`:UHF` は常に SCF を実行する。 |
| `orbital_input_dir` | `nothing` | `:load_orbitals` で読む `orbitals_up.csv`、`orbitals_down.csv` のあるフォルダ。各行列は $L\times L$ で、占有軌道を先頭列に並べる。 |
| `random_seed` | `1234` | `:random` の乱数シード。 |
| `output_root` | スクリプトと同じ場所の `results_vault` | `julia simulation.jl <name>` で指定した名前のフォルダに保存する。省略時は計算モードと境界条件から名前を付ける。同名のフォルダがあれば終了する。 |
| `initial_step` | L-BFGS 法は `1.0`、最急降下法は `0.1` | 各手法の探索方向に沿った Armijo 直線探索の開始刻み幅。 |
| `VAP_SETTINGS.min_step` | `1e-12` | 許容する最小の刻み幅。開始刻み幅以下の正数。 |
| `VAP_SETTINGS.backtrack_factor` | `0.5` | 直線探索で刻み幅を縮める係数。0 と 1 の間。 |
| `VAP_SETTINGS.armijo_constant` | `1e-4` | Armijo 条件で要求する減少量の係数。0 と 1 の間。 |
| `VAP_SETTINGS.gradient_tol` | `1e-8` | 両スピンの勾配の Frobenius ノルムの最大値に対する収束閾値。 |
| `VAP_SETTINGS.energy_tol` | `1e-10` | 直前の採択ステップの全エネルギー差に対する収束閾値。 |
| `VAP_SETTINGS.maxiter` | `10_000` | VAP の最大更新回数。 |
| `VAP_SETTINGS.memory` | `10` | L-BFGS で保持する採択ステップと勾配差の組数。正の整数。 |

## `simulation.jl` の出力

| ファイル | 内容 |
| --- | --- |
| `report.txt` | 設定、収束状態、実行した段階の比較表、実行情報。比較表には全・運動・相互作用エネルギーと各段階の状態の $\langle S^2\rangle$ を記録する。UHF を経由しない VAP の初期射影は `Initial projection`。実行情報には UTC の開始日時、ソースの SHA-256 識別子、Julia の版、Julia と BLAS のスレッド数を記録する。射影の既存診断値は各段階の節で読める。 |
| `inputs/density.csv`、`inputs/orbitals_up.csv`、`inputs/orbitals_down.csv` | 外部入力を使用した場合に、読み込んだファイルの内容を保存する。各ファイルの SHA-256 は `report.txt` に記録する。 |
| `projection_weights.csv` | 節点 $x_k$、回転角 $\beta_k$、射影係数 $w_k$。 |
| `scf_history.csv` | SCF を実行した場合の反復番号、全エネルギー、密度残差。 |
| `vap_history.csv` | VAP を実行した場合の全エネルギー、前ステップからの差、勾配ノルム、採択刻み幅、規格直交誤差。反復番号 0 は初期状態を表す。 |
| `sites.csv` | 最終状態のサイトごとの全電子密度、二重占有率、生成行列式での全電子密度と局所磁化。 |
| `spin_correlation.csv` | 射影を評価した場合の距離別 $\langle\mathbf S_i\cdot\mathbf S_j\rangle$。距離 0 を含め、OBC は $L-1$、PBC は $\lfloor L/2\rfloor$ まで。 |
| `orbitals_up.csv`, `orbitals_down.csv` | 最終状態の占有・非占有軌道。各スピン 1 ファイル。`:load_orbitals` で再使用できる。 |
| `energy_history.png`、`gradient_history.png` | VAP の射影エネルギーと軌道勾配ノルムの反復履歴。勾配ノルムがすべて正なら対数軸で表示する。 |
| `step_history.png` | VAP で採択した刻み幅の履歴。採択された更新がある場合に出力する。 |
| `intrinsic_magnetization.png`、`staggered_magnetization.png` | 生成行列式の局所磁化と交互磁化。交互磁化は局所磁化に $(-1)^i$ を掛けた値。 |
| `spin_correlation.png` | 射影を評価した場合の距離別スピン相関。 |

CSV は UTF-8 BOM 付き。SCF の未収束、VAP の反復上限、直線探索の失敗はそれぞれ `:uhf_not_converged`、`:max_iterations`、`:line_search_failed` として記録し、最後に得られた状態を保存して終了コード 1 を返す。

### 省略した出力

| 項目 | 参照先または理由 |
| --- | --- |
| `vap_results.txt`、`optimization_history.csv` | それぞれ `report.txt`、`vap_history.csv` に対応する。 |
| `intrinsic_density.csv`、`projected_density.csv` | 生成行列式の密度と射影後の密度を `sites.csv` にまとめた。 |
| 各節点の遷移密度・Fock 行列と核の全ダンプ | 勾配と物理量の計算に用いる中間データ。 |
| サイト対ごとのスピン相関行列の CSV | ファイルには距離別平均を保存する。全行列は `simulate().projected.spin_correlation` で参照できる。 |
| 各軌道の固有値一覧と全反復の軌道途中経過 | 固有値は UHF の診断値。再開用に最終軌道を保存する。 |
| 独立した実行ログ、射影後の局所磁化専用ファイル | 収束情報はレポートと反復履歴に集約する。一重項の局所磁化はゼロ。 |

## 実行時間ベンチマーク

Windows で AC アダプターを接続し、プロジェクトルートから `julia --startup-file=no --threads=1 benchmarks/<スクリプト名>` を実行する。開始時と各計測の前後に `GetSystemPowerStatus` で AC 接続を確認する。未接続や状態不明の場合は中止し、計測直後に切断を検出した試行は結果に含めない。電源確認は計測区間外に置く。試行前後の確認の間に切断と再接続が完了すると、その切断は検出できない。

| スクリプト | 比較する条件 | 計測区間と用途 |
| --- | --- | --- |
| `benchmark.jl` | 最急降下法と L-BFGS 法 | OBC・13節点完全射影の `simulate()` 全体。最適化手法だけを比べる短い計測。 |
| `benchmark_integration.jl` | 統合前と統合後の履歴上のコミット | OBC・PBC で `simulate()` 全体と `optimize_vap()` 単体。実装の統合による差を調べる。 |
| `benchmark_projection.jl` | 連立一次方程式法と Gauss–Legendre 求積法 | 現在の実装で OBC・PBC の `simulate()` 全体と `optimize_vap()` 単体。係数計算手法を切り替えたときの差を調べる。 |
| `benchmark_projection_rule.jl` | 完全射影の係数計算手法2種 | `projection_rule()` のバッチだけを測る。OBC・PBC と表記する2組には同じ引数を使い、独立試行として扱う。 |
| `benchmark_half_projection.jl` | 半射影2節点と完全射影13節点 | `projection_rule()` 単体と OBC・PBC の `optimize_vap()` 単体。実行時は新規の出力ディレクトリを引数に渡す。 |
| `diagnose_half_projection_timing.jl` | AC 接続下の既定状態、高性能設定、EcoQoS、CPU 負荷競合 | 係数生成と OBC の VAP について、経過時間・プロセスの CPU 時間・GC 時間を記録する。実行時は新規の出力ディレクトリを引数に渡す。 |

`benchmark.jl` の計算全体は `benchmark_projection.jl` の一部の条件と重なるため、`simulate()` の計測処理を共用する。完全射影の係数生成は `benchmark_projection_rule.jl` と `benchmark_half_projection.jl` の両方に含まれ、1,000回の呼び出しと第1係数の加算を行うバッチを共用する。過去の `benchmark_projection_rule.jl` は加算を行わずに計測していた。診断スクリプトは同じ係数生成バッチと半射影ベンチマークの VAP 計測処理を使い、時間の内訳を追加する。

`reproduce_energy_comparison.jl` はエネルギーの再現・照合用で、実行時間の計測を行わない。

## 検証コマンド

```powershell
julia --startup-file=no test/runtests.jl
```
