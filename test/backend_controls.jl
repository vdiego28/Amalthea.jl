# Shared by public-dispatch tests. An inherited CUDA or legacy kernel
# override can otherwise make both sides of a comparison use the same code.
import Logging: NullLogger, with_logger

const BACKEND_SWITCHES = (
    native = "AMALTHEA_USE_RUST_NATIVE",
    cuda_native = "AMALTHEA_USE_RUST_CUDA_NATIVE",
    stepper = "AMALTHEA_USE_RUST_STEPPER",
    ionisation = "AMALTHEA_USE_RUST_IONISATION",
    raman = "AMALTHEA_USE_RUST_RAMAN",
    dispersion = "AMALTHEA_USE_RUST_DISPERSION",
    qdht = "AMALTHEA_USE_RUST_QDHT",
    native_wisdom = "AMALTHEA_NATIVE_FFTW_WISDOM",
    deterministic = "AMALTHEA_NATIVE_DETERMINISTIC",
)

function with_backend_defaults(f)
    withenv(f, (name => nothing for name in BACKEND_SWITCHES)...,
            "AMALTHEA_NATIVE_GPU" => nothing, "AMALTHEA_QDHT_BLAS" => nothing)
end

function observed_solve(f, expected; native=nothing, legacy=nothing)
    with_backend_defaults() do
        withenv("AMALTHEA_USE_RUST_NATIVE" => native, "AMALTHEA_USE_RUST_STEPPER" => legacy) do
            last, warned = RK45._LAST_STEPPER_TYPE[], RK45._NATIVE_FALLBACK_WARNED[]
            try
                RK45._LAST_STEPPER_TYPE[] = nothing
                result = with_logger(f, NullLogger())
                report = Amalthea.backend_report()
                @test report.config.native == (native != "0")
                @test report.config.stepper == (legacy == "1")
                @test report.last_stepper_type isa Type && report.last_stepper_type <: expected
                return result
            finally
                RK45._LAST_STEPPER_TYPE[] = last
                RK45._NATIVE_FALLBACK_WARNED[] = warned
            end
        end
    end
end

# A different eligibility check failing first must not satisfy a guard test.
function check_ineligible(f, reason)
    result = try
        f()
        nothing # Returning an exception object is still a successful call.
    catch err
        err isa RK45.NativeIneligible || rethrow()
        err
    end
    @test result isa RK45.NativeIneligible
    if result isa RK45.NativeIneligible
        @test occursin(reason, result.msg)
    end
    return result
end
