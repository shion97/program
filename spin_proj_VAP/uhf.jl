using LinearAlgebra
using DelimitedFiles
using Printf
using Plots

"""
このプログラムでは反強磁敵な状態からup,upの並び、down,downの並びを作る

↓ ↑ ↓ ↑ ↓ ↑ ↑ ↓ ↑ ↓ ↓ ↑ ↓ ↑  

こんな感じ(あくまで例)
"""

# =============== 計算設定（ここを編集） ===============

# パラメータ
L = 50                # サイト数
t = 1.0                # ホッピング積分
U = 4.0               # オンサイト相互作用
N_up = 25             # 0 <= N_up <= L
N_down = 25           # 0 <= N_down <= L
boundary = "OBC"      # "PBC": 周期的境界条件、"OBC": 開放境界条件

# ファイルの扱い
initial_mode = :manual  # :manual か :load を選ぶ
initial_density_amplitude = 0.2
flip_sites = nothing    # ドメインウォールを入れるときは例として 3:6
input_csv = "results_vault/反強磁性/density_checkpoint.csv"    # pathは相対pathで入力
output_csv = "density_checkpoint.csv"
result_dir_name = "soliton_nothing"

# 計算の設定
mixing = 0.25   # 密度混合割合
tol = 1e-8   # 収束判定 
maxiter = 10_000    # 最大反復回数

# png出力ファイル名
energy_plot_file = "scf_energy.png"
residual_plot_file = "scf_residual.png"
orbital_plot_file = "final_orbital_energies.png"
initial_density_plot_file = "initial_density_magnetization.png"
final_density_plot_file = "final_density_magnetization.png"
staggered_plot_file = "staggered_magnetization.png"
report_file = "uhf_results.txt"
const ELECTRON_DENSITY_LIMITS = (-0.001, 0.001)
const LOCAL_MAGNETIZATION_LIMITS = (-1.5, 1.5)

# 位相欠陥なしの UHF 参照値（L=50、t=1、U=4、N_up=N_down=25）。
const DEFECT_FREE_ENERGIES = Dict(
    "PBC" => (energy=-23.45526199454771, E_kin=-43.88999203084567, E_int=20.43473003629796),
    "OBC" => (energy=-23.01307070372055, E_kin=-43.11071268975617, E_int=20.09764198603562),
)
# ===========================================

# =============== 入出力用補助 ===============
function result_directory()
    result_dir_name === nothing && return joinpath(pwd(), "outputs")
    result_dir_name isa AbstractString || error("result_dir_nameはnothingまたはフォルダ名にしてください")
    (!isempty(result_dir_name) && result_dir_name ∉ (".", "..") &&
     !occursin(r"[\\/:]", result_dir_name)) || error("result_dir_nameには区切り文字を含まないフォルダ名を指定してください")
    return joinpath(pwd(), "results_vault", result_dir_name)
end

abs_path(name::AbstractString) = joinpath(result_directory(), basename(name))

function print_result(message::AbstractString, report_io)
    print(stdout, message)
    if report_io !== nothing
        print(report_io, message)
        flush(report_io)
    end
end

function write_initial_conditions(report_io)
    println(report_io, "# パラメータ")
    for (name, value) in (("L", L), ("t", t), ("U", U),
                          ("N_up", N_up), ("N_down", N_down), ("boundary", boundary))
        println(report_io, name, " = ", repr(value))
    end
    println(report_io, "\n# 計算の設定")
    for (name, value) in (("mixing", mixing), ("tol", tol), ("maxiter", maxiter))
        println(report_io, name, " = ", repr(value))
    end
    println(report_io, "\n# 初期電子密度")
    println(report_io, "initial_mode = ", repr(initial_mode))
    if initial_mode == :manual
        println(report_io, "initial_density_amplitude = ", initial_density_amplitude)
        println(report_io, "flip_sites = ", repr(flip_sites))
    elseif initial_mode == :load
        println(report_io, "input_csv = ", repr(relpath(abspath(input_csv), pwd())))
    end
    println(report_io, "\n# 計算結果")
    flush(report_io)
end

# =============== 入力・計算用関数 ===============
function validate_density(up, down, L, N_up, N_down)
    length(up) == L && length(down) == L || error("密度の配列長はL=$Lにしてください")
    all(isfinite, up) && all(isfinite, down) || error("密度には有限の数値を指定してください")
    all(x -> 0 <= x <= 1, up) || error("各n_up[i]は0～1である必要があります")
    all(x -> 0 <= x <= 1, down) || error("各n_down[i]は0～1である必要があります")
    isapprox(sum(up), N_up; atol=1e-8, rtol=0) || error("sum(n_up)=$(sum(up)), 指定N_up=$N_up")
    isapprox(sum(down), N_down; atol=1e-8, rtol=0) || error("sum(n_down)=$(sum(down)), 指定N_down=$N_down")
end

function save_density(path, up, down)
    open(path, "w") do io
        print(io, '\ufeff')
        println(io, "site,n_up,n_down")
        for i in eachindex(up)
            @printf(io, "%d,%.17g,%.17g\n", i, up[i], down[i])
        end
    end
end

function load_density(path, L)
    raw = readdlm(path, ',', Float64; skipstart=1)
    size(raw) == (L, 3) || error("CSVは\$L行、3列(site,n_up,n_down)にしてください")
    all(Int.(raw[:, 1]) .== collect(1:L)) || error("CSVのsite列は1からLの順にしてください")
    return Vector{Float64}(raw[:, 2]), Vector{Float64}(raw[:, 3])
end

function initial_densities(nsites, nup, ndown; mode, amplitude, density_csv, flipped_sites=nothing)
    if mode == :load
        flipped_sites === nothing || throw(ArgumentError("flip_sites は :manual で指定してください"))
        return load_density(abspath(density_csv), nsites)
    end
    mode == :manual || throw(ArgumentError("initial_mode は :manual または :load にしてください"))
    0 <= amplitude <= 0.5 || throw(ArgumentError("initial_density_amplitude は 0～0.5 にしてください"))
    up_base, down_base = nup / nsites, ndown / nsites
    scale = amplitude * min(up_base, 1-up_base, down_base, 1-down_base)
    staggered = Float64[(-1)^site for site in 1:nsites]
    staggered .-= sum(staggered) / nsites
    up = up_base .+ scale .* staggered
    down = down_base .- scale .* staggered
    if flipped_sites !== nothing
        flipped_sites isa AbstractUnitRange{<:Integer} && !isempty(flipped_sites) &&
            1 <= first(flipped_sites) <= last(flipped_sites) <= nsites ||
            throw(ArgumentError("flip_sites には 1～L の範囲内の連続区間を指定してください"))
        up[flipped_sites], down[flipped_sites] = down[flipped_sites], up[flipped_sites]
    end
    return up, down
end

function site_density(vectors, N_occ)
    N_occ == 0 && return zeros(size(vectors, 1))
    return vec(sum(abs2, @view(vectors[:, 1:N_occ]); dims=2))
end

function output_density(h0, U, up, down, N_up, N_down)
    eig_up = eigen(Symmetric(h0 + Diagonal(U .* down)))
    eig_down = eigen(Symmetric(h0 + Diagonal(U .* up)))
    next_up = site_density(eig_up.vectors, N_up)
    next_down = site_density(eig_down.vectors, N_down)
    return next_up, next_down, eig_up, eig_down
end

function hf_energy(h0, U, eig_up, eig_down, dens_up, dens_down, input_up, input_down, N_up, N_down)
    psi_up = N_up == 0 ? zeros(eltype(eig_up.vectors), size(eig_up.vectors,1), 0) : @view eig_up.vectors[:, 1:N_up]
    psi_down = N_down == 0 ? zeros(eltype(eig_down.vectors), size(eig_down.vectors,1), 0) : @view eig_down.vectors[:, 1:N_down]
    E_kin = sum(psi_up .* (h0 * psi_up)) + sum(psi_down .* (h0 * psi_down))
    E_int = U * sum(dens_up .* dens_down)
    E_total = E_kin + E_int
    # 固有値は input_up / input_down の平均場から計算されている。
    # 非収束時も成り立つ恒等式を使ってエネルギーを検算する。
    E_check = sum(eig_up.values[1:N_up]) + sum(eig_down.values[1:N_down])
    E_check -= U * sum(input_down .* dens_up .+ input_up .* dens_down)
    E_check += E_int
    @assert abs(E_total - E_check) < 1e-7
    return E_total, E_kin, E_int
end

function hopping_matrix(nsites, hopping, boundary)
    boundary in ("PBC", "OBC") || error("boundaryは\"PBC\"または\"OBC\"にしてください")
    matrix = zeros(Float64, nsites, nsites)
    for site in 1:nsites-1
        matrix[site, site+1] = matrix[site+1, site] = -hopping
    end
    if boundary == "PBC" && nsites > 2
        matrix[1, nsites] = matrix[nsites, 1] = -hopping
    end
    return matrix
end

function solve_uhf(up_init, down_init, N_up, N_down;
                   t=1.0, U=4.0, boundary="OBC", mixing=0.25, tol=1e-10, maxiter=10_000,
                   report_io=nothing, verbose=true)
    L = length(up_init)
    0 <= N_up <= L && 0 <= N_down <= L || error("各スピンの粒子数は0～L")
    0 < mixing <= 1 || error("mixingは0より大きく1以下")
    tol > 0 && maxiter >= 1 || error("tol、maxiterを確認してください")
    up = Float64.(up_init)
    down = Float64.(down_init)
    validate_density(up, down, L, N_up, N_down)

    h0 = hopping_matrix(L, t, boundary)

    iter_hist = Int[]
    residual_hist = Float64[]
    energy_hist = Float64[]

    converged = false
    iterations = 0
    for k in 1:maxiter
        next_up, next_down, eig_up, eig_down = output_density(h0, U, up, down, N_up, N_down)
        residual = max(maximum(abs.(next_up .- up)), maximum(abs.(next_down .- down)))
        E_total, E_kin, E_int = hf_energy(h0, U, eig_up, eig_down, next_up, next_down, up, down, N_up, N_down)

        push!(iter_hist, k)
        push!(residual_hist, residual)
        push!(energy_hist, E_total)

        iterations = k
        if verbose
            print_result(@sprintf("iter=%5d  residual=%.3e  E=%s  E_kin=%s  E_int=%s\n",
                                  k, residual, E_total, E_kin, E_int), report_io)
        end

        if residual < tol
            up .= next_up
            down .= next_down
            converged = true
            break
        end

        up .= (1-mixing) .* up .+ mixing .* next_up
        down .= (1-mixing) .* down .+ mixing .* next_down
    end
    final_up, final_down, eig_up, eig_down = output_density(h0, U, up, down, N_up, N_down)
    final_residual = max(maximum(abs.(final_up .- up)), maximum(abs.(final_down .- down)))
    E_total, E_kin, E_int = hf_energy(h0, U, eig_up, eig_down, final_up, final_down, up, down, N_up, N_down)

    return (
        converged=converged,
        n_up=final_up,
        n_down=final_down,
        charge=final_up .+ final_down,
        magnetization=final_up .- final_down,
        orbital_energies_up=eig_up.values,
        orbital_energies_down=eig_down.values,
        orbitals_up=eig_up.vectors,
        orbitals_down=eig_down.vectors,
        hopping=h0,
        energy=E_total,
        E_kin=E_kin,
        E_int=E_int,
        residual=final_residual,
        iterations=iterations,
        iter_hist=iter_hist,
        residual_hist=residual_hist,
        energy_hist=energy_hist,
    )
end

function plot_density_magnetization(up, down; title)
    sites = eachindex(up)
    # ここ変えた(n_i-1)
    density_plot = plot(sites,  up .+ down .- 1;
        ylabel="n_i-1", label="n_up + n_down", title="$title electron density",
        linewidth=2, marker=:circle, ylims=ELECTRON_DENSITY_LIMITS)
    magnetization_plot = plot(sites, up .- down;
        xlabel="Site i", ylabel="m_i", label="n_up - n_down",
        title="$title local magnetization", linewidth=2, marker=:circle,
        ylims=LOCAL_MAGNETIZATION_LIMITS, legend=:topright)
    hline!(magnetization_plot, [0.0]; label="")
    return plot(density_plot, magnetization_plot; layout=(2, 1), link=:x, size=(800, 700))
end

function plot_staggered_magnetization(initial_up, initial_down, final_up, final_down)
    sites = eachindex(initial_up)
    staggered_sign = (-1) .^ sites
    comparison_plot = plot(sites, staggered_sign .* (initial_up .- initial_down);
        xlabel="Site i", ylabel="(-1)^i m_i", title="Staggered magnetization",
        label="initial", color=:gray, linestyle=:dot, linewidth=2,
        ylims=LOCAL_MAGNETIZATION_LIMITS, legend=:topright, size=(800, 450))
    plot!(comparison_plot, sites, staggered_sign .* (final_up .- final_down);
        label="final", color=:orange, linestyle=:solid, linewidth=2)
    return comparison_plot
end

function plot_orbital_energies(energies_up, energies_down)
    orbital_plot = plot(; xlabel="", xticks=nothing, xaxis=false,
        ylabel="Orbital energy", title="Final orbital energies", legend=:outertopright)
    for (energies, level_span, spin_label, spin_color) in (
        (energies_up, (0.0, 1.0), "Spin up", :blue),
        (energies_down, (2.0, 3.0), "Spin down", :red))
        for (level_index, energy) in enumerate(energies)
            plot!(orbital_plot, collect(level_span), [energy, energy];
                label=level_index == 1 ? spin_label : "", color=spin_color, linewidth=2)
        end
    end
    return orbital_plot
end

function save_plots(result, initial_up, initial_down;
                    energy_path, residual_path, orbital_path, initial_density_path, final_density_path,
                    staggered_path)

    p1 = plot(result.iter_hist, result.energy_hist;
        xlabel="Iteration", ylabel="Energy", label="E_total",
        title="SCF energy history", linewidth=2, marker=:circle)
    savefig(p1, energy_path)

    p2 = plot(result.iter_hist, result.residual_hist;
        xlabel="Iteration", ylabel="Residual", label="residual",
        title="SCF residual history", linewidth=2, marker=:circle,
        yscale=:log10)
    savefig(p2, residual_path)

    p3 = plot_orbital_energies(result.orbital_energies_up, result.orbital_energies_down)
    savefig(p3, orbital_path)

    initial_plot = plot_density_magnetization(initial_up, initial_down; title="Initial")
    savefig(initial_plot, initial_density_path)
    final_plot = plot_density_magnetization(result.n_up, result.n_down; title="Final")
    savefig(final_plot, final_density_path)
    staggered_plot = plot_staggered_magnetization(initial_up, initial_down, result.n_up, result.n_down)
    savefig(staggered_plot, staggered_path)
end

# =============== 実行部分：最初にif文で入力方法を選ぶ ===============
function defect_free_reference(nsites, hopping, interaction, nup, ndown, boundary)
    (nsites, hopping, interaction, nup, ndown) == (50, 1.0, 4.0, 25, 25) || return nothing
    return DEFECT_FREE_ENERGIES[boundary]
end

function run_calculation(report_io)
    write_initial_conditions(report_io)
    up0, down0 = initial_densities(L, N_up, N_down; mode=initial_mode,
                                   amplitude=initial_density_amplitude, density_csv=input_csv,
                                   flipped_sites=flip_sites)
    result = solve_uhf(up0, down0, N_up, N_down;
                       t=t, U=U, boundary=boundary, mixing=mixing, tol=tol, maxiter=maxiter,
                       report_io=report_io)

    print_result(@sprintf("\nN_up=%d N_down=%d  N_total=%d\n", N_up, N_down, N_up+N_down), report_io)
    print_result("converged=$(result.converged)\n", report_io)
    if !result.converged
        print_result("SCFは最大反復回数に達しても未収束です。最後の混合密度から再評価した結果を保存します。\n", report_io)
    end
    print_result(@sprintf("iterations=%d  residual=%.3e  E=%s\n",
                         result.iterations, result.residual, result.energy), report_io)
    print_result(@sprintf("E_kin=%s  E_int=%s\n", result.E_kin, result.E_int), report_io)
    reference = defect_free_reference(L, t, U, N_up, N_down, boundary)
    if reference !== nothing
        print_result(@sprintf("delta_E=%s  delta_E_kin=%s  delta_E_int=%s\n",
                             result.energy - reference.energy, result.E_kin - reference.E_kin,
                             result.E_int - reference.E_int), report_io)
    end
    print_result(@sprintf("sum(up)=%.10f  sum(down)=%.10f\n", sum(result.n_up), sum(result.n_down)), report_io)

    save_density(abs_path(output_csv), result.n_up, result.n_down)
    save_plots(result, up0, down0;
        energy_path=abs_path(energy_plot_file),
        residual_path=abs_path(residual_plot_file),
        orbital_path=abs_path(orbital_plot_file),
        initial_density_path=abs_path(initial_density_plot_file),
        final_density_path=abs_path(final_density_plot_file),
        staggered_path=abs_path(staggered_plot_file),
    )

    for filename in (output_csv, energy_plot_file, residual_plot_file, orbital_plot_file,
                     initial_density_plot_file, final_density_plot_file, staggered_plot_file, report_file)
        println("Saved: ", abs_path(filename))
    end
    return result
end

function main()
    mkpath(dirname(abs_path(report_file)))
    open(abs_path(report_file), "w") do report_io
        run_calculation(report_io)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
