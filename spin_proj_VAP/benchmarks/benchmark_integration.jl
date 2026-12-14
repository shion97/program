include("timing.jl")

const REVISIONS = ("5479b87", "a936cac", "2fb3277")

function load_revision(directory, revision; unified)
    work_tree = dirname(@__DIR__)
    git_dir = normpath(joinpath(work_tree, "..", ".git"))
    files = ["spin_proj_VAP/$name.jl" for name in ("simulation", "uhf", "spin_projection", "output")]
    push!(files, unified ? "spin_proj_VAP/projection_kernels.jl" :
                          "UHF_completed_spin_projection_PAV/spin_projection.jl")
    for file in files
        blob = read(`git --git-dir=$git_dir --work-tree=$work_tree show $(revision):$file`)
        path = joinpath(directory, file)
        mkpath(dirname(path))
        write(path, blob)
    end
    namespace = Module(gensym(:Revision))
    Base.include(namespace, joinpath(directory, "spin_proj_VAP", "simulation.jl"))
    return Base.invokelatest(getproperty, namespace, :SpinProjectionVAP)
end

function compare(before, after)
    BLAS.set_num_threads(1)
    println("Julia ", VERSION, " | Julia threads ", Threads.nthreads(),
            " | BLAS threads ", BLAS.get_num_threads(), " | ", Sys.KERNEL, " | ", first(Sys.cpu_info()).model)
    @assert Threads.nthreads() == 1
    rows = [(; optimizer, boundary,
             before=make_case(source, optimizer, boundary; unified=false),
             after=make_case(after, optimizer, boundary; unified=true))
            for (source, optimizer) in zip(before, METHODS) for boundary in BOUNDARIES]

    println("method,boundary,scope,version,trial,elapsed_ms,gc_ms,jit_ms,updates,energy")
    for row in rows
        left, right = row.before.reference, row.after.reference
        @assert left.uhf.energy ≈ right.uhf.energy
        for field in (:energy, :E_kin, :E_int, :singlet_weight)
            @assert isapprox(getproperty(left.projected, field), getproperty(right.projected, field);
                             atol=CONDITIONS.uhf_tol, rtol=0)
        end
        for scope in (:full, :vap)
            interval = Val(scope)
            for case in (row.before, row.after)
                measure(case, interval)
            end
            times = (Float64[], Float64[])
            for trial in 1:TRIALS
                order = isodd(trial) ? (1, 2) : (2, 1)
                for index in order
                    case = (row.before, row.after)[index]
                    sample = measure(case, interval)
                    @assert iszero(sample.compile_time) (row.optimizer, row.boundary, scope, index, trial)
                    push!(times[index], 1000 * sample.time)
                    @printf("%s,%s,%s,%s,%d,%.6f,%.6f,%.6f,%d,%.15f\n",
                            row.optimizer, row.boundary, scope, ("before", "after")[index], trial,
                            1000 * sample.time, 1000 * sample.gctime, 1000 * sample.compile_time,
                            case.reference.history[end].iteration, case.reference.projected.energy)
                end
            end
            @printf("summary %s %s %s | %.3f [%.3f, %.3f] | %.3f [%.3f, %.3f] | %+.2f%%\n",
                    row.optimizer, row.boundary, scope,
                    median(times[1]), extrema(times[1])..., median(times[2]), extrema(times[2])...,
                    100 * (median(times[2]) / median(times[1]) - 1))
            flush(stdout)
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    require_ac_power()
    mktempdir() do directory
        before = map(revision -> load_revision(joinpath(directory, revision), revision; unified=false),
                     REVISIONS[1:2])
        revision = last(REVISIONS)
        after = load_revision(joinpath(directory, revision), revision; unified=true)
        Base.invokelatest(compare, before, after)
    end
end
