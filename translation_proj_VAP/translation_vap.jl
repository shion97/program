include("simulation.jl")

if abspath(PROGRAM_FILE) == @__FILE__
    exit(TranslationVAP.run_simulation(ARGS...))
end
