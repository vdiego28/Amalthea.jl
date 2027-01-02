# The fork and pinned reference run in separate processes. Keep all
# workload arguments and checks here so the two inputs cannot drift.
import LinearAlgebra: norm
import Logging: NullLogger, with_logger
import Random: MersenneTwister

const CONFIGS = Dict(
    "phase_c_reconstruction" => (
        radius=125e-6, flength=0.15, gas=:He, pressure=1.0,
        λ0=800e-9, λlims=(200e-9, 4e-6), trange=1e-12,
        energy=1e-6, τfwhm=30e-15, saveN=50,
    ),
    "readme_v103" => (
        radius=125e-6, flength=3.0, gas=:He, pressure=1.0,
        λ0=800e-9, λlims=(150e-9, 4e-6), trange=1e-12,
        energy=120e-6, τfwhm=10e-15, saveN=2,
    ),
)
function public_call(A, config)
    with_logger(NullLogger()) do
        A.prop_capillary(
            config.radius, config.flength, config.gas, config.pressure;
            config.λ0, config.λlims, config.trange, config.energy,
            config.τfwhm, config.saveN, raman=false, plasma=true,
            kerr=true, shotnoise=false, rng=MersenneTwister(0),
            status_period=Inf,
        )
    end
end

function save_sample(timed, config_name, backend, output_path; stepper=nothing)
    config = CONFIGS[config_name]
    @assert 0 < timed.time < Inf
    @assert timed.value["z"] ≈ range(0, config.flength, length=config.saveN)
    spectra = timed.value["Eω"]
    @assert ndims(spectra) == 2 && size(spectra, 2) == config.saveN && all(isfinite, spectra)
    field = spectra[:, end]
    initial = spectra[:, 1]
    @assert 0 < norm(initial) < Inf && 0 < norm(field) < Inf
    @assert norm(field - initial) > 1e-6 * norm(initial)
    field_path = output_path * ".field.bin"
    mkpath(dirname(output_path))
    open(field_path, "w") do io
        write(io, reinterpret(Float64, vec(field)))
    end

    json_string(value::AbstractString) =
        "\"" * replace(value, "\\" => "\\\\", "\"" => "\\\"") * "\""
    pairs = [
        "schema_version" => "1",
        "config" => json_string(config_name),
        "backend" => json_string(backend),
        "elapsed_seconds" => repr(timed.time),
        "allocated_bytes" => string(timed.bytes),
        "gc_seconds" => repr(timed.gctime),
        "peak_rss_bytes" => string(Sys.maxrss()),
        "field_length" => string(length(field)),
        "field_norm" => repr(norm(field)),
        "field_path" => json_string(field_path),
        "julia_threads" => string(Threads.nthreads()),
    ]
    if !isnothing(stepper)
        push!(pairs, "stepper_type" => json_string(string(stepper)))
    end
    open(output_path, "w") do io
        write(io, "{\n" * join(("  \"$key\": $value" for (key, value) in pairs), ",\n") * "\n}\n")
    end
    println(output_path)
end
