# シミュレーションの実行と設定

このフォルダをカレントディレクトリにして実行する。

```powershell
julia --startup-file=no simulation.jl
```

物理パラメータと SCF の設定は [uhf.jl](../uhf.jl) の冒頭、射影・最適化・出力の設定は [simulation.jl](../simulation.jl) の冒頭で変更する。既定値は 50 サイト、半充填、OBC、$t=1,\ U=4$ の VAP 計算。同じリポジトリにある [既存 PAV の計算ルーチン](../../UHF_completed_spin_projection_PAV/spin_projection.jl) と、UHF スクリプトが使用する Julia の `Plots` を利用する。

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
| `input_csv` | `results_vault/反強磁性/density_checkpoint.csv` | `:load` の入力。ヘッダーは `site,n_up,n_down`。サイトの昇順で `L` 行。 |
| `mixing` | `0.25` | 次の入力密度に混ぜる出力密度の割合。0 より大きく 1 以下。 |
| `tol` | `1e-8` | SCF の密度残差の許容値。 |
| `maxiter` | `10_000` | SCF の最大反復回数。 |

指定の位相欠陥なし UHF 参照値は、$L=50,\ t=1,\ U=4,\ N_\uparrow=N_\downarrow=25$ のとき境界条件に応じて選ぶ。`DEFECT_FREE_ENERGIES` はこの比較用の定数。

### `julia uhf.jl` 専用の出力設定

| 項目 | 既定値 | 設定方法 |
| --- | --- | --- |
| `result_dir_name` | `"soliton_nothing"` | `results_vault` 内のサブフォルダ名。`nothing` の場合は `outputs`。 |
| `output_csv`, `report_file` | `density_checkpoint.csv`, `uhf_results.txt` | 密度チェックポイントと計算レポートのファイル名。 |
| `energy_plot_file`, `residual_plot_file`, `orbital_plot_file` | `scf_energy.png`, `scf_residual.png`, `final_orbital_energies.png` | SCF エネルギー、残差、軌道エネルギーの PNG ファイル名。 |
| `initial_density_plot_file`, `final_density_plot_file`, `staggered_plot_file` | `initial_density_magnetization.png`, `final_density_magnetization.png`, `staggered_magnetization.png` | 初期・最終密度と交互磁化の PNG ファイル名。 |
| `ELECTRON_DENSITY_LIMITS`, `LOCAL_MAGNETIZATION_LIMITS` | `(-0.001, 0.001)`, `(-1.5, 1.5)` | 密度・局所磁化プロットの縦軸範囲。 |

## スピン射影と VAP

| 項目 | 既定値 | 設定方法 |
| --- | --- | --- |
| `calculation_mode` | `:VAP` | `:UHF` は SCF、`:PAV` は初期軌道の射影、`:VAP` は射影エネルギーの変分最適化。 |
| `projection_method` | `:linear_system` | `:linear_system` は連立一次方程式、`:quadrature` は Gauss–Legendre 求積。 |
| `projection_points` | `:auto` | `:auto` で完全射影に必要な最小節点数。これ以上の整数も指定できる。 |
| `initial_orbitals` | `:uhf` | `:uhf` は UHF 収束軌道、`:random` は乱数直交軌道、`:load_orbitals` は軌道 CSV。`:UHF` は常に SCF を実行する。 |
| `orbital_input_dir` | `nothing` | `:load_orbitals` で読む `orbitals_up.csv`、`orbitals_down.csv` のあるフォルダ。各行列は $L\times L$ で、占有軌道を先頭列に並べる。 |
| `random_seed` | `1234` | `:random` の乱数シード。 |
| `output_root` | スクリプトと同じ場所の `outputs` | 計算ごとの出力フォルダを作る場所。 |
| `VAP_SETTINGS.initial_step` | `1.0` | L-BFGS 方向に沿った Armijo 直線探索の開始刻み幅。 |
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
| `report.txt` | 設定、収束状態、UHF・PAV・VAP のうち実行した段階の全・運動・相互作用エネルギー。射影があれば節点数、一重項成分の重み、生成行列式と射影後の $\langle S^2\rangle$ も記録。 |
| `projection_weights.csv` | 節点 $x_k$、回転角 $\beta_k$、一重項射影の重み $w_k$。 |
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

## 検証コマンド

```powershell
julia --startup-file=no tests/runtests.jl
```
