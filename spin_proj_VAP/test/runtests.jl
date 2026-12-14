using LinearAlgebra
using Random
using SHA
using Test

include("benchmark_power.jl")

include(joinpath(@__DIR__, "..", "simulation.jl"))
using .SpinProjectionVAP: solve_uhf, DEFECT_FREE_ENERGIES, project_singlet, simulate

@testset "二つの射影法で同じ二サイト一重項を得る" begin
    orbitals_up = Matrix{Float64}(I, 2, 2)
    orbitals_down = [1.0 -1.0; 1.0 1.0] / sqrt(2)
    hopping = [0.0 -1.0; -1.0 0.0]
    for method in (:linear_system, :quadrature)
        result = project_singlet(orbitals_up, orbitals_down, 1, hopping, 4.0; method, points=3)
        @test result.singlet_weight ≈ 3/4
        @test result.E_kin ≈ -4/3
        @test result.E_int ≈ 8/3
        @test result.charge ≈ [5/3, 1/3]
        @test result.double_occupancy ≈ [2/3, 0]
        @test result.spin_correlation ≈ [1/4 -1/4; -1/4 1/4]
    end
end

@testset "半スピン射影は重なりゼロでも二サイトの一重項を得る" begin
    mktempdir() do directory
        write(joinpath(directory, "orbitals_up.csv"), "orbital_1,orbital_2\n1,0\n0,1\n")
        write(joinpath(directory, "orbitals_down.csv"), "orbital_1,orbital_2\n0,1\n1,0\n")
        params = (; nsites=2, nup=1, ndown=1, projection=:half,
                   orbital_source=:load_orbitals, orbital_directory=directory)
        result = simulate(; params..., mode=:PAV)
        @test result.rule.beta ≈ [0, π]
        @test result.rule.weights == [0.5, 0.5]
        @test result.projected.even_spin_weight ≈ 0.5
        @test result.projected.energy ≈ 0 atol=1e-12
        @test result.projected.charge ≈ [1, 1]
        @test result.projected.spin_correlation ≈ [0.75 -0.75; -0.75 0.75]
        for optimizer in (:lbfgs, :steepest_descent)
            optimized = simulate(; params..., mode=:VAP, optimizer)
            @test optimized.status === :converged
            @test optimized.projected.energy ≈ (4 - sqrt(4^2 + 16))/2 atol=1e-12
        end
    end
end

@testset "半スピン射影は四サイトの S=2 成分を保つ" begin
    mktempdir() do directory
        header = ("orbital_1", "orbital_2", "orbital_3", "orbital_4")
        orbitals = Matrix{Float64}(I, 4, 4)
        SpinProjectionVAP.write_csv(joinpath(directory, "orbitals_up.csv"), header, eachrow(orbitals))
        SpinProjectionVAP.write_csv(joinpath(directory, "orbitals_down.csv"), header, eachrow(orbitals[:, [3, 4, 1, 2]]))
        params = (; nsites=4, nup=2, ndown=2, mode=:PAV, orbital_source=:load_orbitals, orbital_directory=directory)
        half = simulate(; params..., projection=:half, points=3)
        full = simulate(; params...)
        @test length(half.rule.beta) == 2
        @test sum(half.projected.spin_correlation) ≈ 2
        @test sum(full.projected.spin_correlation) ≈ 0 atol=1e-12
        @test_throws ArgumentError simulate(; params..., projection=:unknown)
    end
end

@testset "UHF の境界条件と占有・非占有軌道" begin
    for (boundary, energy) in (("OBC", -2sqrt(2.0)), ("PBC", -4.0))
        result = solve_uhf(fill(1/3, 3), fill(1/3, 3), 1, 1;
                           U=0.0, boundary)
        @test result.converged
        @test result.energy ≈ energy
        @test result.orbitals_up' * result.orbitals_up ≈ I
        @test result.orbitals_down' * result.orbitals_down ≈ I
    end
    @test DEFECT_FREE_ENERGIES["PBC"].energy == -23.45526199454771
    @test DEFECT_FREE_ENERGIES["OBC"].energy == -23.01307070372055
end

@testset "二サイト VAP は厳密な基底状態エネルギーに収束する" begin
    result = simulate(; nsites=2, nup=1, ndown=1, boundary_condition="OBC")
    @test result.status === :converged
    @test result.uhf.energy ≈ -0.5 atol=1e-10
    @test result.projected.energy ≈ (4 - sqrt(4^2 + 16))/2 atol=1e-12
    @test result.projected.energy < result.initial_projection.energy < result.uhf.energy
    @test result.orbitals_up' * result.orbitals_up ≈ I
    @test result.orbitals_down' * result.orbitals_down ≈ I
    @test maximum(row.orthogonality_error for row in result.history) < 1e-10
    @test result.initial_projection.intrinsic_spin_squared > 0
    @test result.projected.intrinsic_spin_squared > 0
    mktempdir() do root
        path = SpinProjectionVAP.save_results(root, result; name="two_site")
        @test path == joinpath(root, "two_site")
        report = read(joinpath(path, "report.txt"), String)
        comparison = split(report, "[Stage comparison]\n")[end]
        rows = split.(filter(line -> occursin(r"^(UHF|PAV|VAP),", line), split(comparison, '\n')), ',')
        @test first.(rows) == ["UHF", "PAV", "VAP"]
        if length(rows) == 3
            @test parse.(Float64, rows[1][2:end]) ≈ [-0.5, -1.0, 0.5, 0.75] atol=1e-7
            @test parse.(Float64, rows[2][2:end]) ≈ [-0.8, -1.6, 0.8, 0] atol=1e-7
            @test parse(Float64, rows[3][2]) ≈ (4 - sqrt(4^2 + 16))/2 atol=1e-12
            @test abs(parse(Float64, rows[3][5])) < 1e-12
        end
        @test_throws ArgumentError SpinProjectionVAP.save_results(root, result; name="two_site")
        @test_throws ArgumentError SpinProjectionVAP.save_results(root, result; name="../escape")
        png_signature = UInt8[0x89, 0x50, 0x4e, 0x47, 0x0d, 0x0a, 0x1a, 0x0a]
        for filename in ("energy_history.png", "gradient_history.png", "step_history.png",
                         "intrinsic_magnetization.png", "staggered_magnetization.png", "spin_correlation.png")
            @test isfile(joinpath(path, filename)) && read(joinpath(path, filename))[1:8] == png_signature
        end
    end
end

@testset "比較表に実行した段階だけを記録する" begin
    conditions = (; nsites=2, nup=1, ndown=1)
    mktempdir() do directory
        cases = (
            ("uhf", simulate(; conditions..., ndown=0, mode=:UHF, interaction=0.0),
             r"\nUHF,[^\n]+,0\.75\s*\z"),
            ("failed_scf", simulate(; conditions..., mode=:VAP, uhf_maxiter=1),
             r"\nUHF,[^\n]+\s*\z"),
            ("random", simulate(; conditions..., mode=:VAP, orbital_source=:random, seed=12),
             r"\nInitial projection,[^\n]+\nVAP,[^\n]+\s*\z"),
        )
        for (name, result, expected) in cases
            path = SpinProjectionVAP.save_results(directory, result; name)
            comparison = split(read(joinpath(path, "report.txt"), String), "[Stage comparison]\n")[end]
            @test occursin(expected, comparison)
            @test count(==('\n'), strip(comparison)) == (name == "random" ? 2 : 1)
        end
    end
end

@testset "保存した軌道から射影結果を再現する" begin
    params = (; nsites=2, nup=1, ndown=1)
    result = simulate(; params..., mode=:PAV, orbital_source=:random, seed=12)
    mktempdir() do root
        path = SpinProjectionVAP.save_results(root, result; name="two_site")
        @test read(joinpath(path, "sites.csv"))[1:3] == UInt8[0xef, 0xbb, 0xbf]
        report = read(joinpath(path, "report.txt"), String)
        @test occursin("status = :converged", report)
        @test occursin(r"(?m)^started_at_utc = \d{4}-\d\d-\d\dT\d\d:\d\d:\d\d(?:\.\d+)?Z$", report)
        @test occursin(r"(?m)^source_sha256 = [0-9a-f]{64}$", report)
        @test occursin("julia_version = $VERSION\n", report)
        @test occursin("julia_threads = $(Threads.nthreads())\n", report)
        @test occursin("blas_threads = $(BLAS.get_num_threads())\n", report)
        @test !ispath(joinpath(path, "inputs"))
        @test occursin(r"\[Stage comparison\]\nstage,energy,E_kin,E_int,spin_squared\nPAV,[^\n]+\s*\z", report)
        @test length(readlines(joinpath(path, "projection_weights.csv"))) == 2
        resumed = simulate(; params..., mode=:PAV, orbital_source=:load_orbitals, orbital_directory=path)
        @test resumed.projected.energy ≈ result.projected.energy
        @test resumed.projected.spin_correlation ≈ result.projected.spin_correlation
        saved = SpinProjectionVAP.save_results(root, resumed; name="resumed")
        saved_report = read(joinpath(saved, "report.txt"), String)
        for filename in ("orbitals_up.csv", "orbitals_down.csv")
            input = read(joinpath(path, filename))
            @test isfile(joinpath(saved, "inputs", filename))
            @test read(joinpath(saved, "inputs", filename)) == input
            @test occursin("inputs/$filename.sha256 = $(bytes2hex(sha256(input)))", saved_report)
        end
    end
end

@testset "ドメインウォールの初期化は指定区間の磁化を反転する" begin
    for boundary in ("OBC", "PBC")
        case = (; nsites=6, nup=3, ndown=3, boundary_condition=boundary, mode=:UHF, uhf_maxiter=1)
        staggered = simulate(; case...)
        flipped = simulate(; case..., flipped_sites=3:4)
        @test flipped.config.flipped_sites == 3:4
        @test !(flipped.uhf.magnetization ≈ staggered.uhf.magnetization)
    end
end

@testset "UHF の密度読込には入力 CSV を指定する" begin
    params = (; nsites=2, nup=1, ndown=1, mode=:UHF, density_mode=:load, interaction=0.0)
    @test_throws ArgumentError("density_csv に初期密度 CSV のパスを指定してください") simulate(; params...)
    mktempdir() do directory
        checkpoint = joinpath(directory, "density.csv")
        input = "site,n_up,n_down\r\n1,0.5,0.5\r\n2,0.5,0.5\r\n"
        write(checkpoint, input)
        result = simulate(; params..., density_csv=checkpoint)
        @test result.status === :converged
        @test result.uhf.energy ≈ -2.0
        write(checkpoint, "changed after calculation")
        saved = SpinProjectionVAP.save_results(directory, result; name="density_input")
        @test read(joinpath(saved, "inputs", "density.csv"), String) == input
        @test occursin("inputs/density.csv.sha256 = $(bytes2hex(sha256(input)))",
                       read(joinpath(saved, "report.txt"), String))
    end
end

@testset "解析的な軌道勾配は射影エネルギーの方向微分と一致する" begin
    nsites, noccupied = 6, 3
    rng = MersenneTwister(24)
    up = Matrix(qr(randn(rng, nsites, nsites)).Q)
    down = Matrix(qr(randn(rng, nsites, nsites)).Q)
    hopping = diagm(1 => fill(-1.0, nsites-1), -1 => fill(-1.0, nsites-1))
    occupied_column, virtual_column = 1, noccupied+1
    angle = 1e-5
    for method in (:linear_system, :quadrature)
        reference = project_singlet(up, down, noccupied, hopping, 4.0; method, gradient=true)
        @test reference.projection_points == 2
        for (orbitals, gradient, spin) in ((up, reference.gradient_up, :up), (down, reference.gradient_down, :down))
            energies = Float64[]
            for step in (-angle, angle)
                rotated = copy(orbitals)
                rotated[:, occupied_column] .= cos(step) .* orbitals[:, occupied_column] .+ sin(step) .* orbitals[:, virtual_column]
                rotated[:, virtual_column] .= -sin(step) .* orbitals[:, occupied_column] .+ cos(step) .* orbitals[:, virtual_column]
                trial_up, trial_down = spin === :up ? (rotated, down) : (up, rotated)
                push!(energies, project_singlet(trial_up, trial_down, noccupied, hopping, 4.0; method).energy)
            end
            @test (energies[2] - energies[1]) / (2 * angle) ≈ 2 * gradient[1, 1] atol=1e-8
        end
    end
    @test_throws ArgumentError project_singlet(up, down, noccupied, hopping, 4.0; points=1)
end

@testset "空格子と完全充填は一重項" begin
    for (noccupied, expected_energy) in ((0, 0.0), (2, 8.0))
        result = simulate(; nsites=2, nup=noccupied, ndown=noccupied)
        @test result.status === :converged
        @test result.projected.energy ≈ expected_energy
        @test result.projected.singlet_weight ≈ 1
        @test isapprox(sum(result.projected.spin_correlation), 0; atol=1e-12)
    end
end

@testset "同一の上下スピン軌道は一重項射影で変化しない" begin
    result = simulate(; nsites=2, nup=1, ndown=1, interaction=0.0, mode=:PAV)
    @test result.projected.singlet_weight ≈ 1
    @test result.projected.energy ≈ -2.0
    @test abs(result.projected.intrinsic_spin_squared) < 1e-12
end

@testset "4・6 サイト OBC の VAP は一重項基底エネルギーを下回らない" begin
    # 固定粒子数の Fock 基底で S=0 に制限した Hubbard 行列の最小固有値。
    for (nsites, exact) in ((4, -1.9531453086845518), (6, -3.0925653195053915))
        result = simulate(; nsites, nup=nsites÷2, ndown=nsites÷2, boundary_condition="OBC")
        @test result.status === :converged
        @test exact - 1e-12 <= result.projected.energy <= result.initial_projection.energy
    end
end

@testset "50 サイト OBC の VAP は最急降下法より少ない更新で同じエネルギーに収束する" begin
    reference_energy = -23.707256908519014
    steepest = simulate(; optimizer=:steepest_descent)
    lbfgs = simulate()
    @test steepest.status === lbfgs.status === :converged
    @test steepest.history[end].iteration == 45
    @test lbfgs.history[end].iteration == 9
    @test steepest.projected.energy ≈ reference_energy atol=steepest.config.vap_settings.energy_tol rtol=0
    @test lbfgs.projected.energy ≈ steepest.projected.energy atol=lbfgs.config.vap_settings.energy_tol rtol=0
end
