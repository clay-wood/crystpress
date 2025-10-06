using Printf

const R  = 8.31446261815324      # J/mol/K
const T0 = 298.15                # K
const P0 = 1.0e5                 # Pa (1 bar)
bar(x)  = x * 1.0e5              # bar -> Pa
ubar(x) = x / 1.0e5              # Pa -> bar

# ============== Phase type & store ==============
"""
Phase parameters (HP98 forms; **SI units**):
- Gf0, Hf0  : J/mol at (T0,P0)
- S0        : J/mol/K at (T0,P0)
- Cp (a,b,c,d) for: Cp = a + b*T + c/T^2 + d/√T  [J/mol/K]
- V0        : m^3/mol  (at 298 K, 1 bar)
- alpha0    : 1/K      (HP98 a°; see V(T,1bar) formula)
- K0        : Pa       (isothermal bulk modulus at 298 K)
"""
Base.@kwdef struct Phase
    name::String
    Gf0::Float64
    Hf0::Float64
    S0::Float64
    a::Float64
    b::Float64
    c::Float64
    d::Float64
    V0::Float64
    alpha0::Float64
    K0::Float64
end

# Central registry
const PHASES = Dict{String,Phase}()

# ============== HP98 heat capacity (analytic) ==============
Cp(T, ph::Phase) = ph.a + ph.b*T + ph.c/T^2 + ph.d/sqrt(T)

"""
∫_{T0}^{T} Cp dT  and  ∫_{T0}^{T} (Cp/T) dT   [J/mol], [J/mol/K]
"""
function cp_integrals(T::Float64, ph::Phase)
    a,b,c,d = ph.a, ph.b, ph.c, ph.d
    H = a*(T-T0) + 0.5*b*(T^2 - T0^2) - c*(1/T - 1/T0) + 2d*(sqrt(T)-sqrt(T0))
    S = a*log(T/T0) + b*(T-T0) - 0.5*c*(1/T^2 - 1/T0^2) - 2d*(1/sqrt(T) - 1/sqrt(T0))
    return H,S
end

# ============== HP98 thermal expansion & EOS (k∞ = 4) ==============
"""
V(T, 1 bar) using HP98 expression:
V(T,1bar) = V0 * [ 1 + α0 (T-298) - 20 α0 (√T - √298) ].
"""
function V_1bar(T::Float64, ph::Phase)
    α0 = ph.alpha0
    return ph.V0 * (1 + α0*(T - T0) - 20*α0*(sqrt(T) - sqrt(T0)))
end

"""
K_T(T) [Pa] with HP98 default linear slope.
Note: If you have a better K(T) for a phase, patch here.
"""
K_T(T::Float64, ph::Phase) = ph.K0 * (1 - 1.5e-4*(T - T0))

"""
V(T,P) with Murnaghan (k∞=4): V(T,P)=V(T,1bar) * (1 + 4P/K_T)^(-1/4)
"""
function V_TP(T::Float64, P::Float64, ph::Phase)
    V1T = V_1bar(T, ph)
    KT  = K_T(T, ph)
    return V1T * (1 + 4P/KT)^(-0.25)
end

"""
Exact pressure work at fixed T:
∫_{P0}^{P} V(T,P') dP' = V(T,1bar) * (K_T/3) * [(1+4P/K_T)^(3/4) - (1+4P0/K_T)^(3/4)]
"""
function V_work(T::Float64, P::Float64, ph::Phase; Pref::Float64=P0)
    V1T = V_1bar(T, ph)
    KT  = K_T(T, ph)
    f(x) = (1 + 4x/KT)^(0.75)
    return V1T * (KT/3) * (f(P) - f(Pref))
end

# ============== μ(T,P) for a pure solid (HP98) ==============
"""
μ(T,P) = [H0 + ∫Cp dT] - T [S0 + ∫Cp/T dT] + [∫ V dP] + C

C = (G0 - (H0 - T0 S0)) to anchor to tabulated Gf0 at (T0,P0).
"""
function mu(T::Float64, P::Float64, ph::Phase)
    H0, S0, G0 = ph.Hf0, ph.S0, ph.Gf0
    Hint, Sint = cp_integrals(T, ph)
    G_T_1bar   = (H0 + Hint) - T*(S0 + Sint)
    C_anchor   = G0 - (H0 - T0*S0)
    return G_T_1bar + C_anchor + V_work(T, P, ph; Pref=P0)
end

# ============== Fugacity activities (placeholders) ==============
"""
Fugacity-based activity for a pure fluid component, using f ≈ φ y P.
Defaults: φ=1, y=1 → a = P(bar)/1bar = P(bar).
You can replace these with Pitzer–Sterner implementations keeping the signature.
"""
a_H2O(; T::Float64, P::Float64, y::Float64=1.0, ϕ::Float64=1.0) = ϕ*y*ubar(P)
a_CO2(; T::Float64, P::Float64, y::Float64=1.0, ϕ::Float64=1.0) = ϕ*y*ubar(P)

# ============== Reaction utilities ==============
"""
K_solid(T,P; solids) where `solids` is Dict(name => ν)
Returns lnK = -ΔG°/(RT), with ΔG° built from μ_solid(T,P) of listed solids only.
"""
function lnK_solid(T::Float64, P::Float64; solids::Dict{String,Float64})
    ΔG = 0.0
    for (nm, ν) in solids
        ph = get(PHASES, nm, nothing)
        ph === nothing && error("Unknown phase: $nm")
        ΔG += ν * mu(T, P, ph)
    end
    return -ΔG/(R*T)
end

"lnQ for reaction (a): Forsterite + Enstatite + 2 H2O → Chrysotile  ⇒  Q = 1/a_H2O^2"
function lnQ_serpentinization(; T::Float64, P::Float64, aH2O::Float64)
    return -2.0 * log(aH2O)
end

"""
σc = (RT/Vm_precip) * (lnQ - lnK)  for given precipitating phase.
Vm at (T,P) from the precipitate's EOS.
"""
function sigma_c_from_lnQ_lnK(T::Float64, P::Float64; lnQ::Float64, lnK::Float64, precip::String)
    ph = get(PHASES, precip, nothing)
    ph === nothing && error("Unknown precipitate phase: $precip")
    Vm = V_TP(T, P, ph)                      # m^3/mol
    return (R*T / Vm) * (lnQ - lnK)          # Pa
end

# Convenience: full σc(T,P) for reaction (a)
function sigma_c_serpentinization(; T::Float64, P::Float64, yH2O::Float64=1.0, phiH2O::Float64=1.0)
    # solids stoichiometry (products +, reactants -), **no fluids here**
    solids = Dict("chrysotile"=>+1.0, "forsterite"=>-1.0, "enstatite"=>-1.0)
    lnK = lnK_solid(T, P; solids=solids)
    aH2O = a_H2O(T=T, P=P, y=yH2O, ϕ=phiH2O)
    lnQ  = lnQ_serpentinization(T=T, P=P, aH2O=aH2O)
    return sigma_c_from_lnQ_lnK(T, P; lnQ=lnQ, lnK=lnK, precip="chrysotile")
end

# Demo (kept name for backward compatibility)
function demo_sigma_c_serpentinization(; Ts_K = collect(303.15:5.0:373.15), P_MPa::Float64=10.0)
    P = P_MPa * 1e6
    buf = IOBuffer()
    @printf(buf, "# T(K), sigma_c(MPa)  [reaction (a)]\n")
    for T in Ts_K
        σ  = sigma_c_serpentinization(T=T, P=P) / 1e6
        @printf(buf, "%.2f, %.6f\n", T, σ)
    end
    print(String(take!(buf)))
    return nothing
end

# ============== Example PHASES (placeholder numbers) ==============
# Thermodynamic parameters from Holland & Powell (1998)
function _load_example_phases!()
    PHASES["forsterite"] = Phase(
    name="forsterite",
    Gf0=-2052.75e3, Hf0=-2171.85e3, S0=95.10,         # J/mol, J/mol, J/mol/K
    a=0.2333e3, b=0.1494e-2, c=-603.8e3, d=-1.8697e3, # Cp: J/K, J/K^2, J·K, J·K^{-1/2}
    V0=4.366e-5, alpha0=6.13e-5, K0=1250e8            # m^3/mol, 1/K, Pa (kbar→Pa)
    )

    PHASES["enstatite"] = Phase(
        name="enstatite",
        Gf0=-2915.53e3, Hf0=-3090.26e3, S0=132.50,
        a=0.3562e3, b=-0.2990e-2, c=-596.9e3, d=-3.1853e3,
        V0=6.262e-5, alpha0=5.05e-5, K0=1070e8
    )

    PHASES["chrysotile"] = Phase(
        name="chrysotile",
        Gf0=-4030.75e3, Hf0=-4358.46e3, S0=221.30,
        a=0.6247e3, b=-2.0770e-2, c=-1721.8e3, d=-5.6194e3,
        V0=10.746e-5, alpha0=4.70e-5, K0=525e8
    )

    PHASES["brucite"] = Phase(
        name="brucite",
        Gf0=-834.31e3, Hf0=-924.97e3, S0=64.50,
        a=0.1584e3, b=-0.4076e-2, c=-1052.3e3, d=-1.1713e3,
        V0=2.463e-5, alpha0=13.0e-5, K0=48e8
    )

    PHASES["magnesite"] = Phase(
        name="magnesite",
        Gf0=-1027.74e3, Hf0=-1111.59e3, S0=65.10,
        a=0.1864e3, b=-0.3772e-2, c=0.0, d=-1.8862e3,
        V0=2.803e-5, alpha0=6.48e-5, K0=1460e8
    )

    PHASES["quartz"] = Phase(
        name="quartz",
        Gf0=-856.46e3, Hf0=-910.88e3, S0=41.50,
        a=0.1107e3, b=-0.5189e-2, c=0.0, d=-1.1283e3,
        V0=2.269e-5, alpha0=0.65e-5, K0=750e8   # Landau terms omitted (not needed here)
    )
end
_load_example_phases!()