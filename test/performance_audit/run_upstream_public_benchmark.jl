#!/usr/bin/env julia

using Luna
include("public_case.jl")

Luna.set_fftw_mode(Symbol(get(ENV, "AMALTHEA_AUDIT_FFTW_MODE", "estimate")))
Luna.set_fftw_threads(1)

length(ARGS) == 2 || error(
    "usage: run_upstream_public_benchmark.jl phase_c_reconstruction|readme_v103 OUTPUT_JSON")
config_name, output_path = ARGS

config = CONFIGS[config_name]

public_call(Luna, config)
public_call(Luna, config)
GC.gc()
timed = @timed public_call(Luna, config)
save_sample(timed, config_name, "upstream", output_path)
