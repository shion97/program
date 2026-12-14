module SpinProjectionVAP

using Dates
using Random
using SHA
using Plots
include("uhf.jl")
include("spin_projection.jl")

# 計算条件と UHF の設定は uhf.jl の冒頭
calculation_mode = :VAP                  # :UHF, :PAV, :VAP
projection_type = :full                  # :full, :half
projection_method = :linear_system       # :linear_system, :quadrature
projection_points = :auto                # :auto または整数
vap_optimizer = :lbfgs                   # :lbfgs, :steepest_descent
initial_orbitals = :uhf                  # :uhf, :random, :load_orbitals
orbital_input_dir = nothing              # :load_orbitals の入力フォルダ
random_seed = 1234
output_root = joinpath(@__DIR__, "results_vault") # 生成物の出力先

const VAP_SETTINGS = (
    initial_step=1.0,
    min_step=1e-12,
    backtrack_factor=0.5,
    armijo_constant=1e-4,
    gradient_tol=1e-8,
    energy_tol=1e-10,
    maxiter=10_000,
    memory=10,
)
const STEEPEST_DESCENT_SETTINGS = merge(VAP_SETTINGS, (; initial_step=0.1))

const ENERGY_ROUNDOFF_ULPS = 8
const SIMULATION_SOURCES = ("simulation.jl", "uhf.jl", "spin_projection.jl", "projection_kernels.jl", "output.jl")
const SOURCE_SHA256 = bytes2hex(sha256(join((
    bytes2hex(open(sha256, joinpath(@__DIR__, filename))) for filename in SIMULATION_SOURCES
), '\n')))

function rotate_basis(orbitals, rotation)
    nvirtual, noccupied = size(rotation)
    generator = [zeros(noccupied, noccupied)  -rotation';
                 rotation                      zeros(nvirtual, nvirtual)]
    return orbitals * exp(generator)
end

gradient_norm(result) = max(norm(result.gradient_up), norm(result.gradient_down))
orthogonality_error(up, down) = max(norm(up' * up - I), norm(down' * down - I))

function lbfgs_direction(gradient, corrections)
    isempty(corrections) && return -gradient
    direction = copy(gradient)
    coefficients = zeros(eltype(gradient), length(corrections))
    for index in reverse(eachindex(corrections))
        displacement, gradient_change, curvature = corrections[index]
        coefficients[index] = dot(displacement, direction) / curvature
        direction .-= coefficients[index] .* gradient_change
    end
    _, latest_gradient_change, latest_curvature = last(corrections)
    direction .*= latest_curvature / sum(abs2, latest_gradient_change)
    for index in eachindex(corrections)
        displacement, gradient_change, curvature = corrections[index]
        coefficient = dot(gradient_change, direction) / curvature
        direction .+= (coefficients[index] - coefficient) .* displacement
    end
    return -direction
end

function optimize_vap(orbitals_up, orbitals_down, noccupied, hopping, interaction, rule, optimizer, settings)
    use_lbfgs = optimizer === :lbfgs
    memory = hasproperty(settings, :memory) ? settings.memory : VAP_SETTINGS.memory
    0 < settings.min_step <= settings.initial_step < Inf &&
        0 < settings.backtrack_factor < 1 && 0 < settings.armijo_constant < 1 &&
        0 < settings.gradient_tol < Inf && 0 < settings.energy_tol < Inf &&
        settings.maxiter isa Integer && settings.maxiter >= 1 &&
        (!use_lbfgs || (memory isa Integer && memory >= 1)) ||
        throw(ArgumentError("VAP_SETTINGS の値を確認してください"))

    current = evaluate_projection(orbitals_up, orbitals_down, noccupied, hopping, interaction, rule; gradient=true)
    gradient = 2 .* hcat(current.gradient_up, current.gradient_down)
    corrections = Tuple{typeof(gradient), typeof(gradient), eltype(gradient)}[]
    up_columns = 1:noccupied
    down_columns = noccupied+1:2noccupied
    @views initial_spin_squared = spin_squared(orbitals_up[:, 1:noccupied], orbitals_down[:, 1:noccupied])
    initial_projection = (; current.energy, current.E_kin, current.E_int,
                           intrinsic_spin_squared=initial_spin_squared)
    initial_projection = merge(initial_projection, rule.projection === :half ?
                               (; current.even_spin_weight) : (; current.singlet_weight))
    history = [(iteration=0, energy=current.energy, delta_energy=0.0,
                gradient_norm=gradient_norm(current), step=0.0,
                orthogonality_error=orthogonality_error(orbitals_up, orbitals_down))]
    status = :max_iterations
    for iteration in 0:settings.maxiter
        current_norm = history[end].gradient_norm
        if current_norm < settings.gradient_tol && abs(history[end].delta_energy) <= settings.energy_tol
            status = :converged
            break
        end
        iteration == settings.maxiter && break

        # 最急降下法の既定刻み幅は g に対して定義され、gradient は 2g。
        direction = use_lbfgs ? lbfgs_direction(gradient, corrections) : -0.5 .* gradient
        slope_magnitude = -dot(gradient, direction)
        if use_lbfgs && !(0 < slope_magnitude < Inf)
            empty!(corrections)
            direction = -gradient
            slope_magnitude = sum(abs2, gradient)
        end
        roundoff = ENERGY_ROUNDOFF_ULPS * eps(max(1.0, abs(current.E_kin) + abs(current.E_int)))
        step = settings.initial_step
        accepted = false
        while step >= settings.min_step
            displacement = step .* direction
            @views trial_up = rotate_basis(orbitals_up, displacement[:, up_columns])
            @views trial_down = rotate_basis(orbitals_down, displacement[:, down_columns])
            trial = evaluate_projection(trial_up, trial_down, noccupied, hopping, interaction, rule; gradient=true)
            delta_energy = trial.energy - current.energy
            trial_norm = gradient_norm(trial)
            predicted_decrease = step * slope_magnitude
            armijo = delta_energy <= -settings.armijo_constant * predicted_decrease
            # エネルギーの差が丸め誤差に埋もれる場合は勾配の減少で進行を判定する。
            near_precision = predicted_decrease <= roundoff && abs(delta_energy) <= roundoff &&
                             (trial_norm < current_norm || trial_norm < settings.gradient_tol)
            if armijo || near_precision
                trial_gradient = 2 .* hcat(trial.gradient_up, trial.gradient_down)
                if use_lbfgs
                    # 共に回転する基底では測地線に沿う平行移動で接ベクトルの成分が変わらない。
                    gradient_change = trial_gradient - gradient
                    curvature = dot(displacement, gradient_change)
                    if 0 < curvature < Inf
                        length(corrections) == memory && popfirst!(corrections)
                        push!(corrections, (displacement, gradient_change, curvature))
                    end
                end
                push!(history, (iteration=iteration+1, energy=trial.energy, delta_energy=delta_energy,
                                gradient_norm=trial_norm, step=step,
                                orthogonality_error=orthogonality_error(trial_up, trial_down)))
                orbitals_up, orbitals_down, current = trial_up, trial_down, trial
                gradient = trial_gradient
                accepted = true
                break
            end
            step *= settings.backtrack_factor
        end
        if !accepted
            status = :line_search_failed
            break
        end
    end
    return (; orbitals_up, orbitals_down, initial_projection, history, status)
end

function load_orbitals(directory, nsites)
    directory isa AbstractString || throw(ArgumentError("orbital_input_dir にフォルダを指定してください"))
    inputs = [filename => read(joinpath(directory, filename))
              for filename in ("orbitals_up.csv", "orbitals_down.csv")]
    orbitals_up, orbitals_down = [readdlm(IOBuffer(bytes), ',', Float64; skipstart=1) for (_, bytes) in inputs]
    check_orbitals(orbitals_up, nsites)
    check_orbitals(orbitals_down, nsites)
    return orbitals_up, orbitals_down, inputs
end

function simulate(; nsites::Integer=L, nup::Integer=N_up, ndown::Integer=N_down, hopping::Real=t, interaction::Real=U,
                  boundary_condition=boundary, mode=calculation_mode, projection=projection_type,
                  method=projection_method, points=projection_points,
                  orbital_source=initial_orbitals, orbital_directory=orbital_input_dir, seed=random_seed,
                  density_mode=initial_mode, density_amplitude=initial_density_amplitude, density_csv=input_csv,
                  flipped_sites=flip_sites,
                  uhf_mixing=mixing, uhf_tol=tol, uhf_maxiter=maxiter, optimizer=vap_optimizer,
                  vap_settings=optimizer === :steepest_descent ? STEEPEST_DESCENT_SETTINGS : VAP_SETTINGS)
    run_metadata = (; started_at_utc=string(now(UTC), "Z"), source_sha256=SOURCE_SHA256,
                    julia_version=VERSION, julia_threads=Threads.nthreads(), blas_threads=BLAS.get_num_threads())
    mode in (:UHF, :PAV, :VAP) || throw(ArgumentError("calculation_mode は :UHF、:PAV または :VAP にしてください"))
    optimizer in (:lbfgs, :steepest_descent) || throw(ArgumentError("vap_optimizer は :lbfgs または :steepest_descent にしてください"))
    nsites >= 2 && 0 <= nup <= nsites && 0 <= ndown <= nsites && (mode === :UHF || nup == ndown) ||
        throw(ArgumentError("L ≥ 2、0 ≤ N_σ ≤ L にしてください。射影には N_up = N_down が必要です"))
    isfinite(hopping) && isfinite(interaction) || throw(ArgumentError("t と U には有限の実数を指定してください"))
    rule = mode === :UHF ? nothing : projection_rule(nsites, nup, method, points; projection)
    config = (; nsites, nup, ndown, hopping, interaction, boundary_condition, mode, projection, method, points,
              orbital_source, orbital_directory, seed, density_mode, density_amplitude, density_csv, flipped_sites,
              uhf_mixing, uhf_tol, uhf_maxiter, optimizer, vap_settings)
    uhf = nothing
    inputs = Pair{String,Vector{UInt8}}[]
    if mode === :UHF || orbital_source === :uhf
        up, down, density_input = initial_densities(nsites, nup, ndown; mode=density_mode,
                                                   amplitude=density_amplitude, density_csv, flipped_sites)
        density_input === nothing || push!(inputs, "density.csv" => density_input)
        uhf = solve_uhf(up, down, nup, ndown; t=hopping, U=interaction, boundary=boundary_condition,
                        mixing=uhf_mixing, tol=uhf_tol, maxiter=uhf_maxiter)
        orbitals_up, orbitals_down = uhf.orbitals_up, uhf.orbitals_down
        if mode === :UHF || !uhf.converged
            status = uhf.converged ? :converged : :uhf_not_converged
            return (; config, run_metadata, inputs, uhf, orbitals_up, orbitals_down, status,
                     initial_projection=nothing, initial_basis=nothing, projected=nothing, rule, history=nothing)
        end
    elseif orbital_source === :random
        rng = MersenneTwister(seed)
        orbitals_up = Matrix(qr(randn(rng, nsites, nsites)).Q)
        orbitals_down = Matrix(qr(randn(rng, nsites, nsites)).Q)
    elseif orbital_source === :load_orbitals
        orbitals_up, orbitals_down, inputs = load_orbitals(orbital_directory, nsites)
    else
        throw(ArgumentError("initial_orbitals は :uhf、:random または :load_orbitals にしてください"))
    end

    hopping_operator = uhf === nothing ? hopping_matrix(nsites, hopping, boundary_condition) : uhf.hopping
    initial_projection = initial_basis = history = nothing
    status = :converged
    if mode === :VAP
        initial_basis = (; orbitals_up, orbitals_down)
        optimized = optimize_vap(orbitals_up, orbitals_down, nup, hopping_operator, interaction, rule, optimizer, vap_settings)
        (; orbitals_up, orbitals_down, initial_projection, history, status) = optimized
    end
    projected = evaluate_projection(orbitals_up, orbitals_down, nup, hopping_operator, interaction, rule; observables=true)
    return (; config, run_metadata, inputs, uhf, orbitals_up, orbitals_down, status,
            initial_projection, initial_basis, projected, rule, history)
end

include("output.jl")

function run_simulation(name="$(calculation_mode)_$(boundary)", optimizer=String(vap_optimizer),
                        projection=String(projection_type))
    result = simulate(; optimizer=Symbol(optimizer), projection=Symbol(projection))
    directory = save_results(output_root, result; name)
    print(stdout, read(joinpath(directory, "report.txt"), String))
    println("\n出力先 ", directory)
    return result.status === :converged ? 0 : 1
end

end

if abspath(PROGRAM_FILE) == @__FILE__
    exit(SpinProjectionVAP.run_simulation(ARGS...))
end
