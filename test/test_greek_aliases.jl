using TestItems

@testitem "Greek aliases" tags=[:sim_interface] begin
    using Amalthea

    names = ((:λ0, (:lambda0, :lam0, :wavelength)),
             (:λlims, (:lambda_lims, :lam_lims, :wavelength_lims)),
             (:τfwhm, (:tau_fwhm, :tfwhm, :duration)),
             (:τw, (:tau_w, :tw)), (:ϕ, (:phi, :phase)),
             (:δt, (:delta_t, :dt)), (:Δλ, (:delta_lambda, :dlambda)))
    resolve = Fields.resolve_greek_aliases
    for (canonical, aliases) in names
        @testset "$alias → $canonical" for alias in aliases
            @test resolve((alias => 7, :energy => 1)) == Dict(canonical => 7, :energy => 1)
            @test_throws "Duplicate keyword" resolve((canonical => 1, alias => 2))
            @test_throws "Duplicate keyword" resolve((alias => 2, canonical => 1))
        end
        @test_throws "Duplicate keyword" resolve((first(aliases) => 1, last(aliases) => 2))
    end

    common = (energy=1e-12, trange=400e-15, shotnoise=false)
    args = (100e-6, 0.1, :He, 1)
    unicode = (λ0=800e-9, τfwhm=10e-15, λlims=(200e-9, 4e-6))
    ascii = (lambda0=800e-9, tau_fwhm=10e-15, lambda_lims=(200e-9, 4e-6))
    o1 = prop_capillary(args...; common..., unicode...)
    o2 = prop_capillary(args...; common..., ascii...)
    @test o1["Eω"] == o2["Eω"]
    @test_throws "Duplicate keyword" prop_capillary(args...; common..., unicode..., lambda0=800e-9)

    gp1 = Pulses.GaussPulse(λ0=800e-9, τfwhm=10e-15, energy=1e-12)
    gp2 = Pulses.GaussPulse(lambda0=800e-9, tau_fwhm=10e-15, energy=1e-12)
    @test gp1.field.λ0 == gp2.field.λ0 == 800e-9
    @test gp1.field.Itshape(5e-15) ≈ 0.5
    @test gp2.field.Itshape(5e-15) ≈ 0.5
end
