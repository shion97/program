# 最急降下法と L-BFGS 法のエネルギー比較

50 サイトの一次元 Hubbard 模型を開放境界（OBC）と半充填（$N_\uparrow=N_\downarrow=25$）、$t=1$、$U=4$ で計算した。同じ交互磁化の初期密度から得た UHF 収束軌道を使い、13 節点の連立一次方程式法で一重項に射影した。VAP の収束閾値は勾配ノルムが $10^{-8}$、エネルギー差が $10^{-10}t$。

| 計算 | 全エネルギー ($t$) | 運動エネルギー ($t$) | 相互作用エネルギー ($t$) | VAP の採択更新回数 | 最終勾配ノルム |
| --- | ---: | ---: | ---: | ---: | ---: |
| UHF | −23.013070703721 | −43.110712689756 | 20.097641986036 | — | — |
| PAV | −23.702545032570 | −44.421941542523 | 20.719396509954 | — | — |
| VAP（最急降下法） | −23.707256908519 | −44.007836026741 | 20.300579118222 | 45 | $9.43\times10^{-9}$ |
| VAP（L-BFGS 法） | −23.707256908519 | −44.007835968808 | 20.300579060289 | 9 | $6.25\times10^{-9}$ |

両法は収束条件を満たし、最終全エネルギーの差は $3.6\times10^{-15}t$。採択更新回数は L-BFGS 法で 80% 減った。各版の既定設定を使い、Armijo 直線探索の開始刻み幅は最急降下法が 0.1、L-BFGS 法が 1.0。L-BFGS 法の履歴は最大 10 組とした。

最急降下法の元の実装はコミット `5479b87`。Julia 1.13.3 で再計算した結果は `results_vault/VAP_OBC_L-BFGS` と `results_vault/VAP_OBC_saikyuukokahou` の `report.txt` にある。同じ計算を別名で保存するには `spin_proj_VAP` フォルダで以下を実行する。

```powershell
$env:OPENBLAS_NUM_THREADS = '1'
julia --startup-file=no --threads=1 simulation.jl VAP_OBC_lbfgs_check lbfgs
julia --startup-file=no --threads=1 simulation.jl VAP_OBC_steepest_check steepest_descent
```
