using TestItems

@testitem "Native FFTW wisdom persistence toggle (AMALTHEA_NATIVE_FFTW_WISDOM)" tags=[:rust] begin
    import Test: @test, @test_skip, @testset
    using Amalthea
    using Amalthea.RK45: RustNativeStepper
    import Scratch: with_scratch_directory
    import Logging: with_logger, NullLogger

    libpath = RK45._LIBAMALTHEA_RK45
    if !isfile(libpath)
        @test_skip "Rust library not found"
    else
        radius = 125e-6
        flength = 0.15
        gas = :He
        pressure = 1.0
        λ0 = 800e-9
        λlims = (200e-9, 4e-6)
        trange = 1e-12

        args = (radius, flength, gas, pressure)
        kw = (; λ0, λlims, trange, raman=false, plasma=false, kerr=true, shotnoise=false,
              energy=1e-6, τfwhm=30e-15)

        Eω, grid, linop, transform, FT, output = with_logger(NullLogger()) do
            Interface.prop_capillary_args(args...; kw...)
        end

        t0 = 0.0
        dt = 0.01

        function stepped_field()
            s = RustNativeStepper(transform, linop, copy(Eω), t0, dt)
            @test RK45.step!(s)
            @test s.tn == dt
            @test all(isfinite, s.yn)
            @test s.yn != Eω
            return s.yn
        end

        # cuFFT has no FFTW wisdom. Use a private Scratch root for both cases.
        mktempdir() do dir
            with_scratch_directory(dir) do
                withenv("AMALTHEA_NATIVE_GPU" => "off") do
                    @test !RK45._gpu_native_eligible(transform, linop, length(Eω))
                    threads = Utils.FFTWthreads()
                    path = joinpath(Utils.cachedir(), "native_fftw_wisdom_$(threads)threads")
                    @test !isfile(path)

                    @testset "T1: default is off, no disk writes" begin
                        withenv("AMALTHEA_NATIVE_FFTW_WISDOM" => nothing) do
                            @test !RK45._native_wisdom_enabled()
                            @test stepped_field() ≈ stepped_field() rtol=1e-13
                            @test !isfile(path)
                        end
                    end

                    @testset "T2: opt-in exports and imports without error" begin
                        withenv("AMALTHEA_NATIVE_FFTW_WISDOM" => "1") do
                            @test RK45._native_wisdom_enabled()
                            first = stepped_field()
                            @test filesize(path) > 0
                            @test stepped_field() ≈ first rtol=1e-13
                            @test filesize(path) > 0
                        end
                    end
                end
            end
        end
    end
end
