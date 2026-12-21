include("benchmark_half_projection.jl")

function benchmark_projection_rule()
    require_ac_power()
    BLAS.set_num_threads(1)
    @assert Threads.nthreads() == 1
    println("Julia ", VERSION, " | Julia threads ", Threads.nthreads(),
            " | BLAS threads ", BLAS.get_num_threads(), " | ", Sys.KERNEL, " | ", first(Sys.cpu_info()).model)
    rows = benchmark_rule_batches()
    println("projection,method,trial,calls,us_per_call,jit_seconds")
    for row in rows
        println(join(row, ","))
    end
    println("projection,method,median_us,min_us,max_us")
    for projection in PROJECTIONS, method in RULE_METHODS
        times = [row[5] for row in rows if row[1] == projection && row[2] == method]
        @printf("%s,%s,%.6f,%.6f,%.6f\n", projection, method, median(times), extrema(times)...)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    benchmark_projection_rule()
end
