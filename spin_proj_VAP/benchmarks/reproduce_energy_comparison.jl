using LinearAlgebra
using Printf

include(joinpath(@__DIR__, "..", "simulation.jl"))
const Sim = SpinProjectionVAP

const CONDITIONS = (; nsites=50, nup=25, ndown=25, hopping=1.0, interaction=4.0,
                    method=:linear_system, points=13, orbital_source=:uhf,
                    density_mode=:manual, density_amplitude=0.2, density_csv=nothing,
                    flipped_sites=nothing, uhf_mixing=0.25, uhf_tol=1e-8, uhf_maxiter=10_000)

const CASES = (
    ("UHF", :UHF, :full, :lbfgs),
    ("PAV_half", :PAV, :half, :lbfgs),
    ("VAP_half_steepest_descent", :VAP, :half, :steepest_descent),
    ("VAP_half_lbfgs", :VAP, :half, :lbfgs),
    ("PAV_full", :PAV, :full, :lbfgs),
    ("VAP_full_steepest_descent", :VAP, :full, :steepest_descent),
    ("VAP_full_lbfgs", :VAP, :full, :lbfgs),
)

const EXPECTED = (
    "OBC" => (
        (-23.013070703721, -43.110712689756, 20.097641986036),
        (-23.013070703721, -43.110712689756, 20.097641986036),
        (-23.013070703721, -43.110712485751, 20.097641782030),
        (-23.013070703721, -43.110712436228, 20.097641732507),
        (-23.702545032570, -44.421941542523, 20.719396509954),
        (-23.707256908519, -44.007836026741, 20.300579118222),
        (-23.707256908519, -44.007835968808, 20.300579060289),
    ),
    "PBC" => (
        (-23.455261994548, -43.889992030846, 20.434730036298),
        (-23.455261994548, -43.889992030846, 20.434730036298),
        (-23.455261994548, -43.889991812901, 20.434729818353),
        (-23.455261994548, -43.889991759776, 20.434729765229),
        (-24.157818578110, -45.224940057454, 21.067121479344),
        (-24.162670695398, -44.802396881255, 20.639726185857),
        (-24.162670695398, -44.802396821205, 20.639726125807),
    ),
)
const COMPONENTS = (:energy, :E_kin, :E_int)

function reproduce(directory)
    BLAS.set_num_threads(1)
    @assert Threads.nthreads() == 1
    @assert !ispath(directory) "出力先が既に存在します"
    rows = []
    for (boundary, expected_rows) in EXPECTED
        @assert length(expected_rows) == length(CASES)
        for ((label, mode, projection, optimizer), expected) in zip(CASES, expected_rows)
            name = "$(boundary)_$label"
            println("Running ", name)
            flush(stdout)
            result = Sim.simulate(; CONDITIONS..., boundary_condition=boundary, mode, projection, optimizer)
            Sim.save_results(directory, result; name)
            @assert result.uhf.converged && result.status === :converged name
            if mode === :VAP
                update = last(result.history)
                settings = result.config.vap_settings
                @assert update.gradient_norm < settings.gradient_tol name
                @assert abs(update.delta_energy) <= settings.energy_tol name
            end
            state = mode === :UHF ? result.uhf : result.projected
            scale = abs(state.E_kin) + abs(state.E_int)
            @assert abs(state.energy - (state.E_kin + state.E_int)) <= eps(scale) name
            for (component, reference) in zip(COMPONENTS, expected)
                actual = getproperty(state, component)
                actual_rounded = @sprintf("%.12f", actual)
                reference_rounded = @sprintf("%.12f", reference)
                push!(rows, (boundary, label, component, reference_rounded, actual, actual_rounded,
                             actual - reference, actual_rounded == reference_rounded, "$name/report.txt"))
            end
        end
    end
    @assert length(rows) == 42
    Sim.write_csv(joinpath(directory, "energy_comparison.csv"),
                  (:boundary, :calculation, :component, :reference, :computed, :computed_12dp,
                   :computed_minus_reference, :matches_12dp, :report), rows)
    println("12-digit matches: ", count(row -> row[8], rows), "/", length(rows))
end

length(ARGS) == 1 || error("新しい出力ディレクトリを引数に指定してください")
reproduce(only(ARGS))
