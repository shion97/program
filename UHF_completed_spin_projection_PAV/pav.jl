include("uhf.jl")
include("spin_projection.jl")

const PAV_QUADRATURE_ORDER = nothing
const PAV_FLIP_SITES = nothing
const PAV_REFERENCE_SITE = 1

function write_pav_csv(path, header, rows)
    open(path, "w") do io
        print(io, '\ufeff')
        println(io, join(header, ','))
        for row in rows
            println(io, join(row, ','))
        end
    end
end

function save_pav_results(directory, uhf, pav, correlation_uhf, model, reference_site)
    open(joinpath(directory, "pav_results.txt"), "w") do io
        for (name, value) in pairs(model)
            println(io, name, " = ", value)
        end
        for (name, value) in (
            ("converged", uhf.converged), ("residual", uhf.residual),
            ("S_max", pav.S_max), ("quadrature_order", pav.quadrature_order),
            ("singlet_weight", pav.singlet_weight), ("reference_site", reference_site),
            ("S2_uhf", spin_squared(uhf.C_up, uhf.C_down)), ("S2_pav", pav.spin_squared),
            ("E_UHF", uhf.energy), ("E_PAV", pav.energy),
            ("E_kin_UHF", uhf.E_kin), ("E_kin_PAV", pav.E_kin),
            ("E_int_UHF", uhf.E_int), ("E_int_PAV", pav.E_int),
            ("delta_E_kin_projection", pav.E_kin - uhf.E_kin),
            ("delta_E_int_projection", pav.E_int - uhf.E_int),
            ("delta_E_projection", pav.energy - uhf.energy), ("sum_charge_PAV", sum(pav.charge)),
            ("max_overlap_condition", maximum(pav.overlap_conditions)),
        )
            println(io, name, " = ", value)
        end
    end
    sites = eachindex(pav.charge)
    write_pav_csv(joinpath(directory, "pav_density.csv"),
        ("site", "charge", "n_up", "n_down", "magnetization"),
        zip(sites, pav.charge, pav.n_up, pav.n_down, pav.magnetization))
    write_pav_csv(joinpath(directory, "double_occupancy.csv"),
        ("site", "double_occupancy_uhf", "double_occupancy_pav"),
        zip(sites, uhf.n_up .* uhf.n_down, pav.double_occupancy))
    for (spin, orbitals) in (("up", uhf.C_up), ("down", uhf.C_down))
        columns = ("orbital_$index" for index in axes(orbitals, 2))
        write_pav_csv(joinpath(directory, "occupied_orbitals_$spin.csv"), ("site", columns...),
                      ((site, view(orbitals, site, :)...) for site in sites))
    end
    write_pav_csv(joinpath(directory, "quadrature_kernels.csv"),
        ("x", "beta", "weight", "norm_kernel", "kinetic_kernel", "interaction_kernel", "overlap_condition"),
        zip(pav.nodes, pav.beta_nodes, pav.weights, pav.norm_kernels, pav.kinetic_kernels,
            pav.interaction_kernels, pav.overlap_conditions))
    for (filename, correlation) in (("spin_correlation_uhf.csv", correlation_uhf),
                                    ("spin_correlation_pav.csv", pav.spin_correlation))
        write_pav_csv(joinpath(directory, filename), ("site", sites...),
                      ((site, view(correlation, site, :)...) for site in sites))
    end
end

function plot_pav_comparison(positions, uhf_values, pav_values; kwargs...)
    return plot(positions, hcat(uhf_values, pav_values); label=["UHF" "PAV"], linewidth=2, kwargs...)
end

function save_pav_plots(directory, uhf, pav, correlation_uhf, boundary, reference_site)
    sites = eachindex(pav.charge)
    density_uhf = uhf.charge .- 1
    density_pav = pav.charge .- 1
    density_limits = extrema(vcat(collect(ELECTRON_DENSITY_LIMITS), density_uhf, density_pav))
    density_plot = plot_pav_comparison(sites, density_uhf, density_pav;
                                      xlabel="Site i", ylabel="n_i - 1", ylims=density_limits)
    savefig(density_plot, joinpath(directory, "density_comparison.png"))
    norm_plot = plot(pav.beta_nodes, pav.norm_kernels;
                     xlabel="β (rad)", ylabel="Norm kernel", marker=:circle, legend=false, ylims=(0, 1))
    savefig(norm_plot, joinpath(directory, "norm_kernel.png"))

    correlation_pav = pav.spin_correlation
    correlation_limit = max(maximum(abs, correlation_uhf), maximum(abs, correlation_pav), eps(Float64))
    correlation_heatmap(matrix, title) = heatmap(sites, sites, matrix; xlabel="Site j", ylabel="Site i",
        title, color=:balance, clims=(-correlation_limit, correlation_limit), aspect_ratio=:equal)
    uhf_heatmap = correlation_heatmap(correlation_uhf, "UHF")
    pav_heatmap = correlation_heatmap(correlation_pav, "PAV")
    staggered_sign = [iseven(site_i-site_j) ? 1 : -1 for site_i in sites, site_j in sites]
    staggered_uhf = correlation_heatmap(staggered_sign .* correlation_uhf, "UHF staggered")
    staggered_pav = correlation_heatmap(staggered_sign .* correlation_pav, "PAV staggered")
    savefig(plot(uhf_heatmap, pav_heatmap, staggered_uhf, staggered_pav;
                 layout=(2, 2), size=(1000, 900)), joinpath(directory, "spin_correlation.png"))

    nsites = length(sites)
    bond_sites = 1:(boundary == "PBC" ? nsites : nsites - 1)
    nearest_neighbor(matrix) = [matrix[site, mod1(site+1, nsites)] for site in bond_sites]
    nearest_plot = plot_pav_comparison(bond_sites, nearest_neighbor(correlation_uhf),
        nearest_neighbor(correlation_pav); xlabel="Bond starting at site i", ylabel="C(i,i+1)")
    savefig(nearest_plot, joinpath(directory, "nearest_neighbor_correlation.png"))

    reference_uhf = correlation_uhf[reference_site, :]
    reference_pav = correlation_pav[reference_site, :]
    reference_sign = staggered_sign[reference_site, :]
    reference_plot = plot_pav_comparison(sites, reference_uhf, reference_pav;
        ylabel="C($reference_site,j)", title="Reference site $reference_site")
    staggered_reference_plot = plot_pav_comparison(sites, reference_sign .* reference_uhf,
        reference_sign .* reference_pav; xlabel="Site j", ylabel="Staggered C($reference_site,j)")
    savefig(plot(reference_plot, staggered_reference_plot; layout=(2, 1), link=:x, size=(800, 650)),
            joinpath(directory, "reference_site_correlation.png"))
end

function compare_pav_cases(afm, dw)
    afm.model == dw.model || throw(ArgumentError("AFM と DW に同一の Hubbard モデルを指定してください"))
    return (
        delta_E_DW_UHF=dw.uhf.energy - afm.uhf.energy,
        delta_E_DW_PAV=dw.pav.energy - afm.pav.energy,
        delta_E_proj_AFM=afm.pav.energy - afm.uhf.energy,
        delta_E_proj_DW=dw.pav.energy - dw.uhf.energy,
    )
end

function pav_main(; quadrature_order=PAV_QUADRATURE_ORDER, flip_sites=PAV_FLIP_SITES,
                    reference_site=PAV_REFERENCE_SITE)
    L isa Integer && L > 0 && N_up == N_down && 0 <= N_up <= L ||
        throw(ArgumentError("PAV は L > 0、0 ≤ N_up = N_down ≤ L の系を対象とします"))
    reference = isnothing(reference_site) ? cld(L, 2) : reference_site
    reference isa Integer && 1 <= reference <= L ||
        throw(ArgumentError("基準サイトは 1 から L の範囲で指定してください"))
    directory = result_directory()
    ispath(directory) && throw(ArgumentError("未使用の実行ディレクトリを指定してください: $directory"))
    mkpath(dirname(directory))
    mkdir(directory)
    uhf = open(abs_path(report_file), "w") do report_io
        run_calculation(report_io; flip_sites)
    end
    uhf.converged && isfinite(uhf.residual) && uhf.residual < tol ||
        error("SCF が収束条件を満たしていません。残差は $(uhf.residual) です")

    pav = solve_pav(uhf.C_up, uhf.C_down, uhf.hopping, U; quadrature_order)
    occupied = build_occupied_matrix(uhf.C_up, uhf.C_down)
    correlation_uhf = spin_correlation_kernel(occupied * occupied', 1.0)
    model = (; L, N_up, N_down, t, U, boundary)
    pav_directory = mkdir(joinpath(directory, "PAV"))
    save_pav_results(pav_directory, uhf, pav, correlation_uhf, model, reference)
    save_pav_plots(pav_directory, uhf, pav, correlation_uhf, boundary, reference)
    println("Saved: ", joinpath(pav_directory, "pav_results.txt"))
    return (; model, uhf, pav)
end

if abspath(PROGRAM_FILE) == @__FILE__
    pav_main()
end
