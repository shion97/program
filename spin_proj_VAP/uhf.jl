using LinearAlgebra
using DelimitedFiles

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
input_csv = nothing

# 計算の設定
mixing = 0.25   # 密度混合割合
tol = 1e-8   # 収束判定 
maxiter = 10_000    # 最大反復回数

# 位相欠陥なしの UHF 参照値（L=50、t=1、U=4、N_up=N_down=25）。
const DEFECT_FREE_ENERGIES = Dict(
    "PBC" => (energy=-23.45526199454771, E_kin=-43.88999203084567, E_int=20.43473003629796),
    "OBC" => (energy=-23.01307070372055, E_kin=-43.11071268975617, E_int=20.09764198603562),
)
# ===========================================

# =============== 入力・計算用関数 ===============
function validate_density(up, down, L, N_up, N_down)
    length(up) == L && length(down) == L || error("密度の配列長はL=$Lにしてください")
    all(isfinite, up) && all(isfinite, down) || error("密度には有限の数値を指定してください")
    all(x -> 0 <= x <= 1, up) || error("各n_up[i]は0～1である必要があります")
    all(x -> 0 <= x <= 1, down) || error("各n_down[i]は0～1である必要があります")
    isapprox(sum(up), N_up; atol=1e-8, rtol=0) || error("sum(n_up)=$(sum(up)), 指定N_up=$N_up")
    isapprox(sum(down), N_down; atol=1e-8, rtol=0) || error("sum(n_down)=$(sum(down)), 指定N_down=$N_down")
end

function load_density(source, L)
    raw = readdlm(source, ',', Float64; skipstart=1)
    size(raw) == (L, 3) || error("CSVは\$L行、3列(site,n_up,n_down)にしてください")
    all(Int.(raw[:, 1]) .== collect(1:L)) || error("CSVのsite列は1からLの順にしてください")
    return Vector{Float64}(raw[:, 2]), Vector{Float64}(raw[:, 3])
end

function initial_densities(nsites, nup, ndown; mode, amplitude, density_csv, flipped_sites=nothing)
    if mode == :load
        flipped_sites === nothing || throw(ArgumentError("flip_sites は :manual で指定してください"))
        density_csv isa AbstractString && !isempty(strip(density_csv)) ||
            throw(ArgumentError("density_csv に初期密度 CSV のパスを指定してください"))
        input = read(abspath(density_csv))
        up, down = load_density(IOBuffer(input), nsites)
        return up, down, input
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
    return up, down, nothing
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
                   t=1.0, U=4.0, boundary="OBC", mixing=0.25, tol=1e-10, maxiter=10_000)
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

function defect_free_reference(nsites, hopping, interaction, nup, ndown, boundary)
    (nsites, hopping, interaction, nup, ndown) == (50, 1.0, 4.0, 25, 25) || return nothing
    return DEFECT_FREE_ENERGIES[boundary]
end
