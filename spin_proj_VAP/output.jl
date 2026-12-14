function write_csv(path, header, rows)
    open(path, "w") do io
        print(io, '\ufeff')
        println(io, join(header, ','))
        for row in rows
            println(io, join(row, ','))
        end
    end
end

function write_energies(io, label, result)
    println(io, "\n[$label]")
    println(io, "energy = ", result.energy)
    println(io, "E_kin = ", result.E_kin)
    println(io, "E_int = ", result.E_int)
end

function write_comparison_row(io, stage, state, state_spin_squared)
    println(io, join((stage, state.energy, state.E_kin, state.E_int, state_spin_squared), ','))
end

function write_stage_comparison(io, result)
    (; nsites, nup, ndown, hopping, interaction, boundary_condition, mode) = result.config
    (; uhf, initial_projection, initial_basis, projected, rule) = result
    println(io, "\n[Stage comparison]")
    println(io, "stage,energy,E_kin,E_int,spin_squared")
    if uhf !== nothing
        @views spin = spin_squared(uhf.orbitals_up[:, 1:nup], uhf.orbitals_down[:, 1:ndown])
        write_comparison_row(io, "UHF", uhf, spin)
    end
    if initial_projection !== nothing
        hopping_operator = uhf === nothing ? hopping_matrix(nsites, hopping, boundary_condition) : uhf.hopping
        initial_state = evaluate_projection(initial_basis.orbitals_up, initial_basis.orbitals_down,
                                            nup, hopping_operator, interaction, rule; observables=true)
        label = uhf === nothing ? "Initial projection" : "PAV"
        write_comparison_row(io, label, initial_projection, sum(initial_state.spin_correlation))
    end
    if projected !== nothing
        write_comparison_row(io, mode, projected, sum(projected.spin_correlation))
    end
end

function write_report(io, result)
    weight_name = result.config.projection === :half ? :even_spin_weight : :singlet_weight
    for (name, value) in pairs(result.config)
        println(io, name, " = ", repr(value))
    end
    println(io, "status = ", repr(result.status))
    if result.uhf !== nothing
        uhf = result.uhf
        write_energies(io, "UHF", uhf)
        println(io, "iterations = ", uhf.iterations)
        println(io, "density_residual = ", uhf.residual)
        (; nsites, hopping, interaction, nup, ndown, boundary_condition) = result.config
        reference = defect_free_reference(nsites, hopping, interaction, nup, ndown, boundary_condition)
        if reference !== nothing
            println(io, "reference_energy = ", reference.energy)
            println(io, "delta_E = ", uhf.energy - reference.energy)
            println(io, "delta_E_kin = ", uhf.E_kin - reference.E_kin)
            println(io, "delta_E_int = ", uhf.E_int - reference.E_int)
        end
    end
    if result.initial_projection !== nothing
        label = result.uhf === nothing ? "Initial projection" : "PAV"
        write_energies(io, label, result.initial_projection)
        println(io, weight_name, " = ", getproperty(result.initial_projection, weight_name))
        println(io, "intrinsic_spin_squared = ", result.initial_projection.intrinsic_spin_squared)
        if result.uhf !== nothing
            println(io, "delta_E_projection = ", result.initial_projection.energy - result.uhf.energy)
        end
    end
    if result.projected !== nothing
        projected = result.projected
        write_energies(io, result.config.mode, projected)
        println(io, "projection_points = ", length(result.rule.nodes))
        println(io, "S_max = ", result.rule.max_spin)
        log_weight_name = Symbol("log_", weight_name)
        println(io, weight_name, " = ", getproperty(projected, weight_name))
        println(io, log_weight_name, " = ", getproperty(projected, log_weight_name))
        println(io, "spin_squared = ", sum(projected.spin_correlation))
        println(io, "intrinsic_spin_squared = ", projected.intrinsic_spin_squared)
        if result.history !== nothing
            println(io, "iterations = ", result.history[end].iteration)
            println(io, "gradient_norm = ", result.history[end].gradient_norm)
            println(io, "delta_E_optimization = ", projected.energy - result.initial_projection.energy)
        elseif result.uhf !== nothing
            println(io, "delta_E_projection = ", projected.energy - result.uhf.energy)
        end
    end
    println(io, "\n[Run metadata]")
    for (name, value) in pairs(result.run_metadata)
        println(io, name, " = ", value)
    end
    for (filename, bytes) in result.inputs
        println(io, "inputs/", filename, ".sha256 = ", bytes2hex(sha256(bytes)))
    end
    write_stage_comparison(io, result)
end

function distance_correlations(correlation, boundary)
    nsites = size(correlation, 1)
    if boundary == "PBC"
        return [sum(correlation[site, mod1(site+distance, nsites)] for site in 1:nsites) / nsites
                for distance in 0:nsites÷2]
    end
    return [sum(correlation[site, site+distance] for site in 1:nsites-distance) / (nsites-distance)
            for distance in 0:nsites-1]
end

function save_series_plot(directory, filename, x, y; xlabel, ylabel, yscale=:identity)
    figure = plot(x, y; xlabel, ylabel, yscale, legend=false, color=:steelblue,
                  linewidth=2, marker=length(x) == 1 ? :circle : :none)
    savefig(figure, joinpath(directory, filename))
end

function save_vap_history_plots(directory, history)
    iterations = getproperty.(history, :iteration)
    energy = getproperty.(history, :energy)
    gradients = getproperty.(history, :gradient_norm)
    save_series_plot(directory, "energy_history.png", iterations, energy;
                     xlabel="VAP iteration", ylabel="Projected energy")
    save_series_plot(directory, "gradient_history.png", iterations, gradients;
                     xlabel="VAP iteration", ylabel="Orbital gradient norm",
                     yscale=all(>(0), gradients) ? :log10 : :identity)
    if length(history) > 1
        steps = getproperty.(view(history, 2:length(history)), :step)
        save_series_plot(directory, "step_history.png", view(iterations, 2:length(iterations)), steps;
                         xlabel="VAP iteration", ylabel="Accepted step size")
    end
end

function save_results(root, result; name)
    (; nsites, boundary_condition) = result.config
    !isempty(strip(name)) && name ∉ (".", "..") && !occursin(r"[\\/:]", name) ||
        throw(ArgumentError("出力名には区切り文字を含まないフォルダ名を指定してください"))
    directory = joinpath(root, name)
    ispath(directory) && throw(ArgumentError("出力先が既に存在します: $directory"))
    mkpath(root)
    mkdir(directory)
    open(joinpath(directory, "report.txt"), "w") do io
        write_report(io, result)
    end
    if !isempty(result.inputs)
        input_directory = mkdir(joinpath(directory, "inputs"))
        for (filename, bytes) in result.inputs
            write(joinpath(input_directory, filename), bytes)
        end
    end
    if result.uhf !== nothing
        uhf = result.uhf
        write_csv(joinpath(directory, "scf_history.csv"), ("iteration", "energy", "density_residual"),
                  zip(uhf.iter_hist, uhf.energy_hist, uhf.residual_hist))
    end
    if result.history !== nothing
        write_csv(joinpath(directory, "vap_history.csv"), keys(first(result.history)), result.history)
        save_vap_history_plots(directory, result.history)
    end
    sites = 1:nsites
    if result.projected === nothing
        uhf = result.uhf
        magnetization = uhf.magnetization
        rows = zip(sites, uhf.charge, uhf.n_up .* uhf.n_down, uhf.charge, uhf.magnetization)
    else
        projected = result.projected
        magnetization = projected.intrinsic_magnetization
        rule = result.rule
        write_csv(joinpath(directory, "projection_weights.csv"), ("x", "beta", "weight"),
                  zip(rule.nodes, rule.beta, rule.weights))
        rows = zip(sites, projected.charge, projected.double_occupancy,
                   projected.intrinsic_charge, projected.intrinsic_magnetization)
        correlations = distance_correlations(projected.spin_correlation, boundary_condition)
        distances = 0:length(correlations)-1
        write_csv(joinpath(directory, "spin_correlation.csv"), ("distance", "spin_correlation"),
                  zip(distances, correlations))
        save_series_plot(directory, "spin_correlation.png", distances, correlations;
                         xlabel="Site distance", ylabel="Spin correlation")
    end
    save_series_plot(directory, "intrinsic_magnetization.png", sites, magnetization;
                     xlabel="Site", ylabel="Intrinsic magnetization")
    staggered_magnetization = (-1) .^ sites .* magnetization
    save_series_plot(directory, "staggered_magnetization.png", sites, staggered_magnetization;
                     xlabel="Site", ylabel="Staggered magnetization")
    write_csv(joinpath(directory, "sites.csv"),
              ("site", "charge", "double_occupancy", "intrinsic_charge", "intrinsic_magnetization"), rows)
    orbital_columns = ["orbital_$index" for index in sites]
    write_csv(joinpath(directory, "orbitals_up.csv"), orbital_columns, eachrow(result.orbitals_up))
    write_csv(joinpath(directory, "orbitals_down.csv"), orbital_columns, eachrow(result.orbitals_down))
    return directory
end
