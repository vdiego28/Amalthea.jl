using TestItems

@testitem "Rk45" tags=[:physics] begin
import FFTW
import Amalthea: RK45
import Test: @test, @testset
import LinearAlgebra: norm

function testinit()
    trange = 32
    ωrange = 160
    samples = 2^(ceil(Int, log2(trange*ωrange/2π)))
    δt = trange/samples
    δω = 2π/trange
    n = collect(range(0, length=samples))
    t = @. (n-samples/2)*δt
    ω = @. (n-samples/2)*δω
    N = 5
    z0 = π/2
    zmax = z0*2

    At = @. N*sech(t)
    Aω = FFTW.fftshift(FFTW.fft(At))

    # Plan on a separate array. FFTW planners may overwrite their input.
    scratch = similar(Aω)
    FT = FFTW.plan_fft!(scratch; flags=FFTW.ESTIMATE)
    IFT = FFTW.plan_ifft!(scratch; flags=FFTW.ESTIMATE)
    Lin = @. -im/2*ω^2
    function Linfunc(out, z)
        @. out = -im/2*ω^2
    end
    function fnl!(out, field, z)
        copyto!(out, field)
        IFT*out
        @. out = im*abs2(out)*out
        FT*out
    end
    function f!(out, field, z)
        fnl!(out, field, z)
        @. out += Lin*field
    end
    return zmax, Aω, f!, Lin, fnl!, Linfunc
end

@testset "Fifth-order soliton over two periods" begin
    zmax, input, f!, Lin, fnl!, Linfunc = testinit()
    args = (0.0, 1e-3, zmax)
    options = (rtol=1e-8, output=true, outputN=501)
    function check_solution(result, limit)
        z, field, steps = result
        @test z == collect(range(0, zmax; length=options.outputN))
        @test size(field) == (length(input), length(z))
        @test steps > 1 && all(isfinite, field)
        @test field[:, 1] == input
        initial = abs2.(input)
        intensity = abs2.(field)
        @test norm(initial) > 0
        @test maximum(norm(column - initial) for column in eachcol(intensity)) > 0.1norm(initial)
        @test intensity[:, end] ≈ initial rtol=limit
        return field
    end
    plain = check_solution(RK45.solve(f!, copy(input), args...; options...), 1e-4)
    withenv("AMALTHEA_USE_RUST_NATIVE" => "0", "AMALTHEA_USE_RUST_STEPPER" => "0") do
        function preconditioned(operator)
            RK45._LAST_STEPPER_TYPE[] = nothing
            result = RK45.solve_precon(fnl!, operator, copy(input), args...; options...)
            @test RK45._LAST_STEPPER_TYPE[] <: RK45.PreconStepper
            check_solution(result, 1e-3)
        end
        fixed = preconditioned(Lin)
        callable = preconditioned(Linfunc)
        @test fixed == callable
        @test abs2.(plain) ≈ abs2.(fixed) rtol=1e-3
    end
end

@testset "ETA is elapsed time" begin
    for (seconds, text) in ((-0.1, "00:00:00"), (0, "00:00:00"),
            (59.999, "00:00:59"), (60, "00:01:00"), (3661, "01:01:01"),
            (86400, "24:00:00"), (356400, "99:00:00"), (356401, "XX:XX:XX"),
            (Inf, "XX:XX:XX"), (NaN, "XX:XX:XX"))
        @test RK45._format_eta(seconds) == text
    end
end
end
