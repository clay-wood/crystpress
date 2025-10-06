using Printf
using CairoMakie

# ---------------------------
# Constants & small utilities
# ---------------------------
const R = 8.31446261815324        # J/mol/K
const Tref = 298.15               # K
const Pref = 1e5                  # Pa
const BAR  = 1e5                  # Pa
const JBAR_to_m3mol = 1e-5        # 1 J/bar/mol = 1e-5 m^3/mol

# ---------------------------
# Types
# ---------------------------
struct EOSParams
    K::Float64     # bulk modulus at Tref, in GPa
    Kp::Float64    # dK/dP (dimensionless)
    alpha::Float64 # linear thermal expansion (approx), 1/K
end

struct Species
    name::String
    ΔHf_ref::Float64        # J/mol (formation enthalpy at Tref, Pref)
    S_ref::Float64          # J/mol/K (entropy at Tref, Pref)
    V0::Float64             # J/bar/mol (i.e., cm^3/mol / 10). Use *JBAR_to_m3mol to get m^3/mol
    cp_basis::Vector{Symbol}
    cp_coeffs::Vector{Float64}
    is_gas::Bool
    eos::Union{EOSParams,Nothing}
end

struct Reaction
    nu::Dict{String,Float64}   # stoichiometric coeffs +prod, -react
    precip::String             # key for the precipitating solid (to get Vm)
end

# ---------------------------
# Cp(T) model & integrals
# ---------------------------
# Basis set (keep simple; you can expand)
const BASIS = Dict{Symbol,Function}(
    :const => t->1.0,
    :T     => t->t,
    :T2    => t->t^2
)

const INT_CP = Dict{Symbol,Function}(
    :const => (a,b)->(b-a),
    :T     => (a,b)->0.5*(b^2-a^2),
    :T2    => (a,b)->(b^3-a^3)/3
)

const INT_CP_over_T = Dict{Symbol,Function}(
    :const => (a,b)->log(b/a),
    :T     => (a,b)->(b-a),
    :T2    => (a,b)->0.5*(b^2-a^2)
)

cp(T, s::Species) = sum(s.cp_coeffs[i]*BASIS[s.cp_basis[i]](T) for i in 1:length(s.cp_basis))
∫Cp(T1,T2,s::Species) = sum(s.cp_coeffs[i]*INT_CP[s.cp_basis[i]](T1,T2) for i in 1:length(s.cp_basis))
∫Cp_over_T(T1,T2,s::Species) = sum(s.cp_coeffs[i]*INT_CP_over_T[s.cp_basis[i]](T1,T2) for i in 1:length(s.cp_basis))

# ---------------------------
# G(T,P) for a species
# ---------------------------
ΔH_T(T, s::Species) = s.ΔHf_ref + ∫Cp(Tref,T,s)
ΔS_T(T, s::Species) = s.S_ref + ∫Cp_over_T(Tref,T,s)
G_T(T, s::Species)  = ΔH_T(T,s) - T*ΔS_T(T,s)

# Birch–Murnaghan P(V) with simple thermal expansion of reference volume
# Returns V at (T,P) in J/bar/mol (same unit as V0).
function V_TP(T::Float64, P::Float64, s::Species)
    # liquids/gases: simple closures to keep runnable
    if s.is_gas
        # CO2 ideal gas molar volume (in m^3/mol), return J/bar/mol
        V_m3 = R*T / P
        return V_m3 / JBAR_to_m3mol
    end
    if s.name == "H2O(l)"
        # simple compressible liquid water (approx) near 25–150C, <= 10 MPa
        V0 = 1.807                 # J/bar/mol at Tref
        α  = 2.7e-4                # 1/K
        βp = 4.5e-10               # 1/Pa (effective compressibility)
        return V0*(1 + α*(T-Tref))*(1 - βp*(P-Pref))
    end

    @assert s.eos !== nothing "EOS needed for solid $(s.name)"
    eos = s.eos::EOSParams
    Vth = s.V0*(1 + eos.alpha*(T-Tref))  # thermal expansion of reference volume

    # Invert 3rd-order BM to match target P (in bar)
    Pbar = P / BAR
    # Bisection on V (units J/bar/mol)
    vmin = 0.3*Vth; vmax = 2.0*Vth
    for _ in 1:60
        vmid = 0.5*(vmin+vmax)
        x = (Vth/vmid)^(1/3)
        Pcalc = (3*eos.K*1e4/2) * (x^7 - x^5) * (1 + (3/4)*(eos.Kp-4)*(x^2-1)) # K in GPa→×1e4 for bar
        if Pcalc > Pbar
            vmin = vmid
        else
            vmax = vmid
        end
    end
    return 0.5*(vmin+vmax)
end

# ∫ V dP from Pref to P (use midpoint rule; accurate in our window)
function ΔG_P(T::Float64, P::Float64, s::Species)
    Pmid = 0.5*(P+Pref)
    Vmid = V_TP(T, Pmid, s)     # J/bar/mol
    return Vmid * ((P-Pref)/BAR)  # (J/bar/mol) * bar = J/mol
end

G(T::Float64, P::Float64, s::Species) = G_T(T,s) + ΔG_P(T,P,s)

# ---------------------------
# K and Q
# ---------------------------
# ΔG°_r from standard states at (T,P): sum ν_i μ_i°, with μ°=G(T,P) here
deltaG0_r(T,P,rxn::Reaction, species::Dict{String,Species}) =
    sum( ν*G(T,P,species[k]) for (k,ν) in rxn.nu )

# logK = -ΔG°/(RT)
logK(T,P,rxn::Reaction,species) = -deltaG0_r(T,P,rxn,species)/(R*T)

# Q from activities provided by the caller (only species present in the dict count)
logQ(rxn::Reaction, activities::Dict{String,Float64}) =
    sum( ν*log(get(activities, k, 1.0)) for (k,ν) in rxn.nu if haskey(activities,k) )

# Molar volume of the precipitating solid in m^3/mol
Vm_precip(T,P,rxn::Reaction,species) = V_TP(T,P,species[rxn.precip]) * JBAR_to_m3mol

# Final σc (Pa). Leave sign (undersaturation ⇒ negative) so you can see where it crosses 0.
sigma_c(T,P,rxn::Reaction,species,activities::Dict{String,Float64}) =
    (R*T/ Vm_precip(T,P,rxn,species)) * (logK(T,P,rxn,species) - logQ(rxn,activities))

# ---------------------------
# Very simple default activities (for direct comparability to your scenarios)
# - solids = 1
# - a_H2O ≈ 1
# - a_CO2 ≈ P/1bar (ideal fugacity placeholder)
# You can swap this with a proper fluid model later.
# ---------------------------
function default_activities(T,P,rxn::Reaction)
    a = Dict{String,Float64}()
    if any(k->k=="h2o", keys(rxn.nu))
        a["h2o"] = 1.0
    end
    if any(k->k=="co2", keys(rxn.nu))
        a["co2"] = P/BAR  # fugacity/1 bar, φ≈1
    end
    return a
end

# ---------------------------
# Minimal thermochemical dataset (runnable; replace with your tables later)
# Units:
#   ΔHf_ref: J/mol; S_ref: J/mol/K; V0: J/bar/mol
# ---------------------------
species = Dict{String,Species}(
    #           name              ΔHf        S      V0      Cp model (const-only here)  is_gas  EOS
    "fo"  => Species("forsterite",  -2.17376e6,  94.0,  4.366, [:const], [120.0], false, EOSParams(125.0,4.2,3.0e-5)),
    "en"  => Species("enstatite",   -1.54813e6,  67.8,  3.133, [:const], [100.0], false, EOSParams(105.0,4.0,2.5e-5)),
    "ctl" => Species("chrysotile",  -4.36560e6, 221.0, 10.85, [:const], [200.0], false, EOSParams( 80.0,4.5,4.0e-5)),
    "q"   => Species("quartz",      -9.10700e5,  41.5,  2.269, [:const], [ 45.0], false, EOSParams( 37.0,6.0,1.1e-5)),
    "mgs" => Species("magnesite",   -1.11169e6,  65.7,  2.855, [:const], [ 80.0], false, EOSParams( 95.0,4.0,3.5e-5)), # Vm fixed
    "nes" => Species("nesquehonite",-1.98440e6, 138.0,  7.526, [:const], [140.0], false, EOSParams( 50.0,5.0,5.0e-5)),
    "h2o" => Species("H2O(l)",      -2.85830e5,  69.9,  1.807, [:const], [ 75.0], false, nothing),
    "co2" => Species("CO2(g)",      -3.93510e5, 213.8,  0.000, [:const], [ 37.0],  true,  nothing)
)

# ---------------------------
# Scenarios
# a) Serpentine precipitation (olivine + enstatite + water → chrysotile)
# b) Magnesite in olivine pit: 0.5 Fo + CO2 → MgCO3 + 0.5 Quartz
# c) Magnesite in serpentine: (1/3)Ctl + CO2 → MgCO3 + (2/3)Quartz + (2/3)H2O
# d) Nesquehonite in olivine pit: 0.5 Fo + CO2 + 3 H2O → Nesq + 0.5 Quartz
# e) Nesquehonite in serpentine: (1/3)Ctl + CO2 + (7/3)H2O → Nesq + (2/3)Quartz
# ---------------------------
scenarios = Dict{String,Reaction}(
    "a" => Reaction(Dict("fo"=>-1.0,"en"=>-1.0,"h2o"=>-2.0,"ctl"=>+1.0), "ctl"),
    "b" => Reaction(Dict("fo"=>-0.5,"co2"=>-1.0,"mgs"=>+1.0,"q"=>+0.5),   "mgs"),
    "c" => Reaction(Dict("ctl"=>-1/3,"co2"=>-1.0,"mgs"=>+1.0,"q"=>2/3,"h2o"=>2/3), "mgs"),
    "d" => Reaction(Dict("fo"=>-0.5,"co2"=>-1.0,"h2o"=>-3.0,"nes"=>+1.0,"q"=>+0.5), "nes"),
    "e" => Reaction(Dict("ctl"=>-1/3,"co2"=>-1.0,"h2o"=>-7/3,"nes"=>+1.0,"q"=>+2/3), "nes")
)

# ---------------------------
# Compute σc grids
# ---------------------------
Tgrid = collect(298.15:1.0:423.15)                 # 25–150 °C
Pgrid = [1e6, 3.5e6, 1.0e7]                        # Pa
σ = Dict{String, Array{Float64,2}}()               # (nT × nP) per scenario

for (key, rxn) in sort(collect(scenarios))
    M = zeros(length(Tgrid), length(Pgrid))
    @printf("\n=== Scenario %s ===\n", key)
    for (i,T) in enumerate(Tgrid), (j,P) in enumerate(Pgrid)
        acts = default_activities(T,P,rxn)
        M[i,j] = sigma_c(T,P,rxn,species,acts)     # Pa
    end
    σ[key] = M
end