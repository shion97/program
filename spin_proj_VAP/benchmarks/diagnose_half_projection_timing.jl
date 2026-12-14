include("ac_power.jl")
using .BenchmarkPower
require_ac_power()

const PROCESS_HANDLE = ccall((:GetCurrentProcess, "kernel32"), Ptr{Cvoid}, ())
const PROCESS_POWER_THROTTLING = Cint(4)
const POWER_THROTTLING_VERSION = UInt32(1)
const EXECUTION_SPEED = UInt32(1)
const FILETIME_TICKS_PER_SECOND = 10_000_000
const WORKER_READY_TIMEOUT_SECONDS = 10
const WORKER_MAX_RUNTIME_NS = 60_000_000_000

function set_affinity(mask)
    ok = ccall((:SetProcessAffinityMask, "kernel32"), Cint, (Ptr{Cvoid}, UInt), PROCESS_HANDLE, mask)
    Base.windowserror("SetProcessAffinityMask", iszero(ok))
end

function available_affinity()
    process_mask, system_mask = Ref{UInt}(0), Ref{UInt}(0)
    ok = ccall((:GetProcessAffinityMask, "kernel32"), Cint, (Ptr{Cvoid}, Ref{UInt}, Ref{UInt}),
               PROCESS_HANDLE, process_mask, system_mask)
    Base.windowserror("GetProcessAffinityMask", iszero(ok))
    return process_mask[]
end

if !isempty(ARGS) && first(ARGS) == "--worker"
    set_affinity(parse(UInt, ARGS[2]))
    open(ARGS[3], "w") do ready
        println(ready, getpid())
    end
    deadline = time_ns() + WORKER_MAX_RUNTIME_NS
    while time_ns() < deadline
    end
    exit()
end

include("benchmark_half_projection.jl")

function process_cpu_seconds()
    created, exited, kernel, user = ntuple(_ -> Ref{UInt64}(0), 4)
    ok = ccall((:GetProcessTimes, "kernel32"), Cint,
               (Ptr{Cvoid}, Ref{UInt64}, Ref{UInt64}, Ref{UInt64}, Ref{UInt64}),
               PROCESS_HANDLE, created, exited, kernel, user)
    Base.windowserror("GetProcessTimes", iszero(ok))
    return (kernel[] + user[]) / FILETIME_TICKS_PER_SECOND
end

function set_execution_qos(eco)
    state = UInt32[POWER_THROTTLING_VERSION, EXECUTION_SPEED, eco ? EXECUTION_SPEED : 0]
    size = Cuint(sizeof(state))
    ok = ccall((:SetProcessInformation, "kernel32"), Cint, (Ptr{Cvoid}, Cint, Ptr{UInt32}, Cuint),
               PROCESS_HANDLE, PROCESS_POWER_THROTTLING, state, size)
    Base.windowserror("SetProcessInformation", iszero(ok))
    actual = UInt32[POWER_THROTTLING_VERSION, 0, 0]
    ok = ccall((:GetProcessInformation, "kernel32"), Cint, (Ptr{Cvoid}, Cint, Ptr{UInt32}, Cuint),
               PROCESS_HANDLE, PROCESS_POWER_THROTTLING, actual, size)
    Base.windowserror("GetProcessInformation", iszero(ok))
    @assert iszero(actual[3] & EXECUTION_SPEED) != eco
end

function sample_rows(stage, rules, cases, references)
    rule_rows = []
    vap_rows = []
    for trial in 1:TRIALS
        for rule_case in (isodd(trial) ? rules : reverse(rules))
            cpu_start = process_cpu_seconds()
            sample = measure_rule_batch(Sim.projection_rule, rule_case...)
            cpu = process_cpu_seconds() - cpu_start
            push!(rule_rows, (stage, rule_case..., trial, CALLS_PER_BATCH, sample.time, cpu,
                              sample.gctime, sample.bytes, sample.compile_time))
        end
    end
    for trial in 1:TRIALS
        for case in (isodd(trial) ? cases : reverse(cases))
            cpu_start = process_cpu_seconds()
            sample = measure_vap(references[case])
            cpu = process_cpu_seconds() - cpu_start
            push!(vap_rows, (stage, case..., trial, sample.time, cpu, sample.gctime,
                             sample.bytes, sample.compile_time))
        end
    end
    return (; rule_rows, vap_rows)
end

function diagnose(directory)
    @assert Threads.nthreads() == 1
    BLAS.set_num_threads(1)
    affinity = available_affinity()
    mask = UInt(1) << trailing_zeros(affinity)
    set_affinity(mask)
    mkdir(directory)
    rules = [(projection, method) for projection in PROJECTIONS for method in RULE_METHODS]
    cases = [(projection, "OBC", optimizer) for optimizer in METHODS for projection in PROJECTIONS]
    references = Dict()
    for (projection, boundary, optimizer) in cases
        result = Sim.simulate(; CONDITIONS..., projection, boundary_condition=boundary, optimizer)
        @assert result.status === :converged && result.uhf.converged
        references[(projection, boundary, optimizer)] = result
        measure_vap(result)
    end
    for case in rules
        measure_rule_batch(Sim.projection_rule, case...)
    end
    println("julia=", VERSION, " threads=", Threads.nthreads(), " blas=", BLAS.get_num_threads(),
            " affinity_mask=", mask)
    sample_rows(:warmup, rules, cases, references)
    rule_rows, vap_rows = [], []
    for stage in (:default, :high, :eco, :contention, :high_after)
        println("START ", stage, " ", Sim.now(Sim.UTC))
        flush(stdout)
        worker = nothing
        try
            stage !== :default && set_execution_qos(stage === :eco)
            if stage === :contention
                ready = joinpath(directory, "worker_pid.txt")
                command = Cmd([Base.julia_cmd().exec; "--startup-file=no"; "--threads=1";
                               @__FILE__; "--worker"; string(mask); ready])
                worker = run(pipeline(command; stdout=devnull); wait=false)
                @assert timedwait(() -> isfile(ready) || process_exited(worker), WORKER_READY_TIMEOUT_SECONDS) == :ok
                @assert isfile(ready) && process_running(worker)
            end
            rows = sample_rows(stage, rules, cases, references)
            if worker !== nothing
                @assert process_running(worker)
            end
            @assert all(row -> iszero(last(row)), rows.rule_rows)
            @assert all(row -> iszero(last(row)), rows.vap_rows)
            append!(rule_rows, rows.rule_rows)
            append!(vap_rows, rows.vap_rows)
        finally
            if worker !== nothing && process_running(worker)
                kill(worker)
                wait(worker)
            end
        end
        println("END ", stage, " ", Sim.now(Sim.UTC))
        flush(stdout)
    end
    require_ac_power()
    measures = (:trial, :wall_seconds, :process_cpu_seconds, :gc_seconds, :allocated_bytes, :jit_seconds)
    Sim.write_csv(joinpath(directory, "projection_diagnostic.csv"),
                  (:stage, :projection, :method, :trial, :calls, measures[2:end]...), rule_rows)
    Sim.write_csv(joinpath(directory, "vap_diagnostic.csv"),
                  (:stage, :projection, :boundary, :optimizer, measures...), vap_rows)
end

diagnose(only(ARGS))
