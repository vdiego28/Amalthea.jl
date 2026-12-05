# Independent setup oracle; the installed Python package never invokes Julia.
ENV["AMALTHEA_USE_RUST_NATIVE"] = "0"
using Amalthea, DelimitedFiles, TOML, CoolProp
const PD = Amalthea.PhysData
coolprop_version = CoolProp.get_global_param_string("version")
reducing_density = CoolProp.PropsSI("Nitrogen", "rhomolar_reducing")
coolprop_version == "8.1.0" && reducing_density == 11183.9 ||
    error("Material references require CoolProp 8.1.0 with nitrogen reducing density 11183.9 mol/m³; loaded $coolprop_version with $reducing_density mol/m³")
root=abspath(ARGS[1]); mkpath(root)
open(joinpath(root,"metadata.toml"),"w") do io
    TOML.print(io,Dict("coolprop"=>coolprop_version,
                      "nitrogen_reducing_density_mol_m3"=>reducing_density,
                      "N_A"=>PD.N_A,"roomtemp"=>PD.roomtemp,"epsilon0"=>PD.ε_0))
end
for gas in PD.gas
    dir=joinpath(root,string(gas)); mkpath(dir)
    states=[(p,t) for t in (273.15,293.15,330.) for p in (0.,.1,1.,10.,50.)]
    thermo=map(states) do (p,t)
        rho=PD.density(gas,p,t)
        [p,t,rho,PD.pressure(gas,rho,t)]
    end
    writedlm(joinpath(dir,"thermo.txt"),permutedims(hcat(thermo...)))
    if gas == :N2
        # Pressure at fixed density remains well conditioned near the critical point.
        near_critical = [[T, d*PD.N_A, PD.pressure(gas, d*PD.N_A, T)]
                         for T in (126.19, 127.0) for d in (6000.0, 11000.0, 15000.0)]
        writedlm(joinpath(dir, "near-critical-pressure.txt"), permutedims(hcat(near_critical...)))
    end
    wavelengths=[200e-9,300e-9,400e-9,800e-9,1030e-9,1600e-9,3e-6]
    optical=map(wavelengths) do wavelength
        polar=PD.sellmeier_gas(gas)(wavelength*1e6)
        index=PD.ref_index(gas,wavelength,1.7,305.)
        [wavelength,real(polar),imag(polar),real(index),imag(index)]
    end
    writedlm(joinpath(dir,"optical.txt"),permutedims(hcat(optical...)))
    if gas != :Air
        gamma=PD.γ3_gas(gas)
        writedlm(joinpath(dir,"gamma3.txt"),[real(gamma) imag(gamma)])
    end
end
println("Exported all gas material fixtures to ",root)
