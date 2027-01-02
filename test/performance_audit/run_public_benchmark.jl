#!/usr/bin/env julia

using Amalthea
include("public_case.jl")

Amalthea.set_fftw_mode(Symbol(get(ENV, "AMALTHEA_AUDIT_FFTW_MODE", "estimate")))
Amalthea.set_fftw_threads(1)

length(ARGS) == 3 || error(
    "usage: run_public_benchmark.jl phase_c_reconstruction|readme_v103 julia|rust OUTPUT_JSON")
config_name, backend, output_path = ARGS
backend in ("julia", "rust") || error("backend must be julia or rust")

config = CONFIGS[config_name]

function run_backend()
    withenv(
        "AMALTHEA_USE_RUST_NATIVE" => (backend == "rust" ? "1" : "0"),
        "AMALTHEA_USE_RUST_STEPPER" => "0",
        "AMALTHEA_USE_RUST_IONISATION" => "0",
        "AMALTHEA_USE_RUST_DISPERSION" => "0",
        "AMALTHEA_NATIVE_GPU" => "off",
        "AMALTHEA_USE_RUST_CUDA_NATIVE" => "0",
        "AMALTHEA_NATIVE_FFTW_WISDOM" => "0",
    ) do
        public_call(Amalthea, config)
    end
end

run_backend()
run_backend()
RK45._LAST_STEPPER_TYPE[] = nothing
GC.gc()
timed = @timed run_backend()
expected = backend == "rust" ? RK45.RustNativeStepper : RK45.PreconStepper
stepper = RK45._LAST_STEPPER_TYPE[]
stepper isa Type && stepper <: expected ||
    error("requested $backend selected $stepper instead of $expected")
save_sample(timed, config_name, backend, output_path; stepper)
