import Logging

# Both index closures capture an update function which owns the optional
# handle. Inspect only the type, without relying on generated field names.
function dispersion_handles(f, T, seen=Base.IdSet())
    handles = T[]
    f in seen && return handles
    push!(seen, f)
    for i in 1:fieldcount(typeof(f))
        child = getfield(f, i)
        child isa T && push!(handles, child)
        child isa Function && append!(handles, dispersion_handles(child, T, seen))
    end
    return handles
end

function check_dispersion(mode, grid, handle_type; loss=true)
    ids = findall(grid.sidx)
    @test !isempty(ids)
    frequencies = grid.ω[ids]
    direct = [Modes.neff(mode, ω) for ω in frequencies]
    function closures(setting)
        withenv("AMALTHEA_USE_RUST_DISPERSION" => setting) do
            @test_logs min_level=Logging.Warn LinearOps.neff_β_grid(grid, mode, grid.referenceλ)
        end
    end
    julia, julia_β = closures(nothing)
    @test isempty(dispersion_handles(julia, handle_type))
    reference = [julia(i; z=0.0) for i in ids]
    @test all(isfinite, reference) && all(isfinite, direct)
    @test maximum(abs.((real.(reference) .- real.(direct)) ./ real.(direct))) < 1e-12
    if loss === false
        @test all(iszero, imag.(direct)) && all(iszero, imag.(reference))
    else
        @test maximum(abs, imag.(direct)) > 1e-10
        @test all(isapprox.(imag.(reference), imag.(direct); rtol=1e-10, atol=1e-20))
    end

    native, native_β = closures("1")
    handle = only(dispersion_handles(native, handle_type))
    @test handle.ptr != C_NULL
    try
        @test_logs min_level=Logging.Warn begin
            values = [native(i; z=0.0) for i in ids]
            @test all(isfinite, values)
            # Maximum relative error requires every active frequency to pass.
            worst = maximum(abs.((values .- reference) ./ reference))
            @test worst < 1e-12
            @test all(isapprox.(imag.(values), imag.(reference); rtol=1e-10, atol=1e-20))
            if loss === false
                @test all(iszero, imag.(values))
            end
            @test values == [native(i; z=0.0) for i in ids]
            for beta in (julia_β, native_β)
                β = [beta(i; z=0.0) for i in ids]
                @test all(isapprox.(β, frequencies ./ PhysData.c .* real.(direct); rtol=1e-12))
            end
            println("Dispersion over $(length(ids)) frequencies, largest relative error=$worst")
        end
    finally
        finalize(handle)
        @test handle.ptr == C_NULL
    end
end

function check_dispersion_cache(make_mode, grid)
    calls = Ref(0)
    function index(ω; z=0)
        calls[] += 1
        return 1.0001 + 0.001z
    end
    mode = make_mode(Capillary.MarcatiliMode(125e-6, 1, 1, :HE, 0.0, index,
                                              (ω; z=0) -> 1.45))
    i = argmin(abs.(grid.ω .- PhysData.wlfreq(grid.referenceλ)))
    n = count(grid.sidx)
    withenv("AMALTHEA_USE_RUST_DISPERSION" => "1") do
        @test_logs min_level=Logging.Warn begin
            neff, β = LinearOps.neff_β_grid(grid, mode, grid.referenceλ)
            calls[] = 0
            a = neff(i; z=0.0)
            @test calls[] == n
            @test β(i; z=0.0) ≈ grid.ω[i] / PhysData.c * real(a)
            @test calls[] == n
            b = neff(i; z=0.1)
            @test calls[] == 2n
            @test abs(a - b) > 1e-5
            @test neff(i; z=0.0) == a
            @test calls[] == 3n
            @test b ≈ Modes.neff(mode, grid.ω[i]; z=0.1) rtol=1e-12
        end
    end
end
