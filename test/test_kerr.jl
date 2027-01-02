using TestItems

@testitem "Kerr" tags=[:sim_propagation] begin
import Test: @test, @testset
import Amalthea: Maths, Nonlinear, PhysData
import FFTW
import LinearAlgebra: norm

# test full / nothg / envelope kerr effect
Nt = collect(range(0, length=2^16))
t = @. (Nt - 2^16/2)*3.430944979182369e-16/4
E = exp.(-0.5.*(t./10e-15).^2).*cos.(2π*PhysData.c/800e-9.*t)
kerrfield = Nonlinear.Kerr_field(1.0)
outf = similar(E)
fill!(outf, 0.0)
kerrfield(outf, E, 1.0)
kerrfieldn = Nonlinear.Kerr_field_nothg(1.0, 2^16)
outn = similar(E)
fill!(outn, 0.0)
kerrfieldn(outn, E, 1.0)
kerrfieldenv = Nonlinear.Kerr_env(1.0)
Eenv = Maths.hilbert(E)
oute = similar(Eenv)
fill!(oute, 0.0)
kerrfieldenv(oute, Eenv, 1.0)

outfω = FFTW.rfft(outf)
outnω = FFTW.rfft(outn)
outeω = FFTW.rfft(real.(oute))
# For cos³(x) the fundamental and third harmonic have amplitudes 3:1.
# A zero response, the wrong sign, or leaving THG on must all be detected.
@test outf ≈ PhysData.ε_0 .* E.^3 rtol=1e-15
fundamental = 1800:2400
# Split midway between the harmonics so neither Gaussian loses a tail.
cut = 1 + round(Int, 2PhysData.c/800e-9 * length(t) * (t[2]-t[1]))
harmonic = (cut+1):length(outfω)
@test argmax(abs.(outfω)) in fundamental
@test norm(outfω[harmonic])/norm(outfω[1:cut]) ≈ 1/3 rtol=1e-12
@testset "$model" for (model, result) in ((:nothg, outnω), (:envelope, outeω))
    @test abs.(result[fundamental]) ≈ abs.(outfω[fundamental]) rtol=1e-15
    @test result[fundamental] ≈ outfω[fundamental] rtol=1e-14
    @test norm(result[harmonic]) < 1e-12 * norm(outfω[harmonic])
end
end
