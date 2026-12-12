# =============================================================================
# 3P0 quark-pair-creation decays A -> B + C (Godfrey--Moats 2015, Appendix A)
# =============================================================================

const _PAIR_FLAVORS = (:u, :d, :s, :c, :b)

"""
    PairCreation3P0(quark_masses; gamma=0.4, pair_weights, phase_space=:relativistic,
                    np=200, nx=64, pmax=6.0)

The ³P₀ quark-pair-creation operator for a two-body strong decay `A → B + C`.
A quark–antiquark pair with vacuum quantum numbers is created; the quark of `A`
ends in `B` and its antiquark in `C` (diagram 1), or the reverse (diagram 2).
All three mesons enter through their own radial waves, so the operator uses the
calculated GIModel wavefunctions of the parent and of both daughters.

`quark_masses` is a [`QuarkMassTable`](@ref); it fixes the recoil arguments of
the overlap integral and is copied into the operator. The states must carry
explicit flavors (`:u`, `:d`, `:s`, `:c`, `:b`); the averaged `:q` label is
rejected because the created pair must be resolved.

| Keyword | Meaning |
|:--|:--|
| `gamma` | pair-creation strength, Ackleh–Barnes–Swanson (ABS) normalization; the Blundell–Godfrey `γ_BG` corresponds to `gamma = γ_BG/√(96π)` |
| `pair_weights` | diagonal of the created-pair flavor matrix, a `NamedTuple` over `u, d, s, c, b`; default `(1,1,1,0,0)/√3` (flavor singlet, `γ_s = γ`). Scale `s` for a suppressed `ss̄` pair |
| `phase_space` | `:relativistic` (`E_B E_C/M_A`), `:nonrelativistic` (`M_B M_C/M_A`), or a function `(A, B, C, P) -> factor` |
| `np`, `nx`, `pmax` | Gauss–Legendre points in `|p|` on `[0, pmax]` (GeV) and in `cos θ` |

## Conventions

The implementation follows Godfrey–Moats 2015 (arXiv:1507.00024), Appendix A.

| Item | Choice |
|:--|:--|
| Helicity amplitude | Eq. (A4): `γ` times the three `L⊗S→J` Clebsch–Gordan coefficients, `⟨1m;1−m|00⟩`, and the spin, flavor and spatial overlaps of both diagrams |
| Spatial integral | Eq. (A5), `√(96π) ∫d³p p Y₁ₘ(p̂) ψ_A(p+P) ψ_B*(p+m₃/(m₁+m₃)P) ψ_C*(p+m₃/(m₂+m₃)P)`; the azimuth is done analytically, the rest by a 2D Gauss–Legendre rule |
| Spin overlaps | explicit sum over the four quark spins, quark-first coupling in every meson |
| Momentum waves | `ψ(p) = (−i)^L Φ_L(p) Y_LM(p̂)`, with `Φ_L` from `momentum_wave`; this keeps the relative phase of mixed-`L` components |
| Normalization | the GM15 constant `√(96π)` with the `1/√3` singlet pair equals the ABS normalization: one diagram with unit flavor weight is `½ P_LS` of ABS |
| Partial waves | Jacob–Wick, Eq. (A14), `B = channel.first` along `+z`; `M_LS` in GeV^-1/2 |
| Width | `Γ = 2π P 𝒮 Φ Σ|M_LS|²`, Eq. (A18), with `𝒮 = 1/2` for identical daughters applied to the width, not to `M_LS` |

Mixing coefficients of [`physical_state`](@ref) enter unchanged: the operator
uses GIModel's `L⊗S` coupling and quark-first spins. Flavor phases are those of
the GI Appendix-B kets used throughout this module (`π⁺ = −ud̄`, `K⁺ = −us̄`). An
overall phase of a decay depends on these external-state phases; widths and
ratios of partial waves within a decay do not.

`matrix_element` returns a `TransitionAmplitude` whose `helicity` entries are
`(M_A, λ_B, M_C) => value` with `M_C = −λ_C`, and whose `terms` list every
component triple and partial wave. [`decay_width`](@ref) converts to MeV.

## Example

```julia
using GIModel, GIModel.QuarkModelTransitions
params, masses = load_parameters_and_quark_masses(default_parameters_path())
vector, pion_basis = BasisState(1, "S", 3, 1), BasisState(1, "S", 1, 0)
# A modest grid for this example; check convergence for quantitative widths.
solver = FiniteDifferenceSolver(ngrid=240, rmax=24.0, nlevels_per_channel=1)
charged = compute_spectrum(params, Meson(masses, :u, :d); levels=[vector, pion_basis], solver)
rho, pi_plus = physical_state(charged, vector), physical_state(charged, pion_basis)
# Resolve pi0 = (u ubar - d dbar)/sqrt(2) in the isospin limit.
up = compute_spectrum(params, Meson(masses, :u, :u); levels=[pion_basis], solver)
down = compute_spectrum(params, Meson(masses, :d, :d); levels=[pion_basis], solver)
u, d = physical_state(up, pion_basis), physical_state(down, pion_basis)
pi_zero = PhysicalState("pi0", (u.mass_GeV + d.mass_GeV)/2,
    [(basis=c.basis, coefficient=sign*c.coefficient/sqrt(2), wave=c.wave)
     for (state, sign) in ((u, 1), (d, -1)) for c in state.components])
operator = PairCreation3P0(masses; gamma=0.4)
amplitude = matrix_element(TwoMesonChannel(pi_plus, pi_zero), operator, rho)
@assert partial_waves(amplitude) == [PartialWave(1, 0)]
@assert decay_width(amplitude) > 0
```

## Related

- [`matrix_element`](@ref) — evaluate an operator between states.
- [`decay_width`](@ref) — the partial width in MeV.
- [`partial_waves`](@ref) — inspect the `M_LS` amplitudes.
- [`TwoMesonChannel`](@ref) — the ordered daughters `B`, `C`.
- [`PseudoscalarEmission`](@ref) — the GI 1985 elementary-emission operator.
- [`mass_correction_factor`](@ref) — the amplitude at another momentum.
"""
struct PairCreation3P0{P} <: StrongDecayOperator
    gamma::Float64
    pair_weights::NamedTuple{(:u, :d, :s, :c, :b),NTuple{5,Float64}}
    quark_masses::QuarkMassTable
    phase_space::P
    np::Int
    nx::Int
    pmax::Float64
end

const _SINGLET_PAIR = (u = 1 / sqrt(3), d = 1 / sqrt(3), s = 1 / sqrt(3), c = 0.0, b = 0.0)

function PairCreation3P0(
    quark_masses::QuarkMassTable;
    gamma::Real = 0.4,
    pair_weights::NamedTuple = _SINGLET_PAIR,
    phase_space = :relativistic,
    np::Integer = 200,
    nx::Integer = 64,
    pmax::Real = 6.0,
)
    isfinite(gamma) || throw(ArgumentError("pair-creation strength gamma must be finite"))
    unknown = setdiff(keys(pair_weights), _PAIR_FLAVORS)
    isempty(unknown) || throw(ArgumentError(
        "pair_weights keys must be among $(_PAIR_FLAVORS), got $(Tuple(unknown))",
    ))
    weights = NamedTuple{_PAIR_FLAVORS}(
        Tuple(Float64(get(pair_weights, f, 0.0)) for f in _PAIR_FLAVORS),
    )
    all(isfinite, weights) || throw(ArgumentError("pair_weights must be finite"))
    phase_space isa Symbol && !(phase_space in (:relativistic, :nonrelativistic)) &&
        throw(ArgumentError(
            "phase_space must be :relativistic, :nonrelativistic or a function, got :$phase_space",
        ))
    np > 0 && nx > 0 || throw(ArgumentError("quadrature sizes np and nx must be positive"))
    isfinite(pmax) && pmax > 0 || throw(ArgumentError("pmax must be finite and positive"))
    all(isfinite(mass) && mass > 0 for mass in values(quark_masses)) ||
        throw(ArgumentError("constituent masses must be finite and positive"))
    return PairCreation3P0(
        Float64(gamma), weights, copy(quark_masses), phase_space,
        Int(np), Int(nx), Float64(pmax),
    )
end

"""Width conversion of GM15 Eq. (A18): `Γ = 2πP 𝒮 Φ Σ|M_LS|²`, reported in MeV."""
struct PairCreationNormalization <: AmplitudeNormalization end

# -----------------------------------------------------------------------------
# Quadrature, harmonics and momentum-space waves
# -----------------------------------------------------------------------------

struct _PairGrid
    p::Vector{Float64}
    x::Vector{Float64}
    weight::Matrix{Float64}   # 2π p² w_p w_x: the azimuth is integrated analytically
end

function _pair_grid(operator::PairCreation3P0)
    tp, wp = QuadGK.gauss(operator.np)
    tx, wx = QuadGK.gauss(operator.nx)
    p = @. operator.pmax * (tp + 1) / 2
    wp = wp .* operator.pmax ./ 2
    weight = [2pi * p[i]^2 * wp[i] * wx[j] for i in eachindex(p), j in eachindex(tx)]
    return _PairGrid(p, collect(tx), weight)
end

# Y_lm(θ, φ=0) = √((2l+1)/4π) d^l_{m0}(θ), Condon--Shortley phase.
_ylm_azimuth0(l::Int, m::Int, x::Real) =
    sqrt((2l + 1) / (4pi)) * wignerd(l, m, 0, clamp(x, -1.0, 1.0))

"""Catmull--Rom interpolation of a sampled momentum wave, zero beyond the grid."""
struct _SampledMomentumWave
    p::Vector{Float64}
    phi::Vector{Float64}
end

function (wave::_SampledMomentumWave)(q::Real)
    pv, fv = wave.p, wave.phi
    n = length(pv)
    (q < pv[1] || q > pv[end]) && return 0.0
    i = clamp(searchsortedlast(pv, q), 1, n - 1)
    h = pv[i+1] - pv[i]
    t = (q - pv[i]) / h
    m0 = i == 1 ? fv[2] - fv[1] : (fv[i+1] - fv[i-1]) * h / (pv[i+1] - pv[i-1])
    m1 = i == n - 1 ? fv[n] - fv[n-1] : (fv[i+2] - fv[i]) * h / (pv[i+2] - pv[i])
    t2, t3 = t^2, t^3
    return (2t3 - 3t2 + 1) * fv[i] + (t3 - 2t2 + t) * m0 +
           (-2t3 + 3t2) * fv[i+1] + (t3 - t2) * m1
end

_momentum_callable(wave::GIModel.OscillatorMomentumWave) = wave
_momentum_callable(wave::GIModel.MeshMomentumWave) = _SampledMomentumWave(wave.p, wave.phi)

"""Radial momentum function `Φ_L` of one component; the `(−i)^L` phase is applied separately."""
function _pair_momentum_wave(component)
    L = orbital_angular_momentum(component.basis.L_label)
    return _momentum_callable(momentum_wave(component.wave, L))
end

# ψ_{L,M}(p + c P ẑ) on the grid: the radial factor (with (−i)^L) and Y_LM for every M.
function _pair_shifted_wave(grid::_PairGrid, radial, L::Int, shift::Float64, P::Float64)
    np, nx = length(grid.p), length(grid.x)
    phase = (-im)^L
    values = Matrix{ComplexF64}(undef, np, nx)
    harmonics = [Matrix{Float64}(undef, np, nx) for _ in -L:L]
    for j in 1:nx, i in 1:np
        p, x = grid.p[i], grid.x[j]
        z = p * x + shift * P
        q = sqrt(max(p^2 * (1 - x^2) + z^2, 0.0))
        xq = q < 1e-14 ? 1.0 : z / q
        values[i, j] = phase * radial(q)
        for M in -L:L
            harmonics[M+L+1][i, j] = _ylm_azimuth0(L, M, xq)
        end
    end
    return values, harmonics
end

# -----------------------------------------------------------------------------
# Spin and flavor overlaps
# -----------------------------------------------------------------------------

"""
⟨χ_B χ_C | χ_A χ^{pair}_{1,−m}⟩ with B = (1,4̄), C = (3,2̄) for diagram 1 and
B = (3,2̄), C = (1,4̄) for diagram 2. GM15 (A13) relates the two diagrams.
"""
function _pair_spin_overlap(diagram::Int, SA, MSA, SB, MSB, SC, MSC, m)
    parent = _coupled_spin(SA, MSA).components
    pair = _coupled_spin(1, -m).components
    spin_b = _coupled_spin(SB, MSB).components
    spin_c = _coupled_spin(SC, MSC).components
    result = 0.0
    for ((s1, s2), a) in parent, ((s3, s4), c) in pair
        b, d = diagram == 1 ?
            (get(spin_b, (s1, s4), 0.0), get(spin_c, (s3, s2), 0.0)) :
            (get(spin_b, (s3, s2), 0.0), get(spin_c, (s1, s4), 0.0))
        result += a * c * b * d
    end
    return result
end

function _pure_flavor(component)
    state = _component_flavor_state(component)
    ((quark, antiquark), phase) = only(state.components)
    quark in _PAIR_FLAVORS && antiquark in _PAIR_FLAVORS || throw(ArgumentError(
        "PairCreation3P0 needs flavors among $(_PAIR_FLAVORS), got ($quark, $antiquark)",
    ))
    return quark, antiquark, phase
end

"""
Flavor terms `(diagram, weight, m1, m2, m3)` of one pure component triple: quark
1 and antiquark 2 belong to `A`, the created pair is quark 3 / antiquark 4.
"""
function _pair_flavor_terms(operator::PairCreation3P0, parent, daughter_b, daughter_c)
    q1, a2, pa = _pure_flavor(parent)
    qb, ab, pb = _pure_flavor(daughter_b)
    qc, ac, pc = _pure_flavor(daughter_c)
    mass(f) = _constituent_mass(operator, f)
    weight = pa * conj(pb) * conj(pc)
    terms = Tuple{Int,Float64,Float64,Float64,Float64}[]
    # Diagram 1: B = (q1, pair antiquark), C = (pair quark, a2).
    if qb == q1 && ac == a2 && ab == qc
        w = operator.pair_weights[ab]
        iszero(w) || push!(terms, (1, weight * w, mass(q1), mass(a2), mass(ab)))
    end
    # Diagram 2: B = (pair quark, a2), C = (q1, pair antiquark).
    if ab == a2 && qc == q1 && qb == ac
        w = operator.pair_weights[qb]
        iszero(w) || push!(terms, (2, weight * w, mass(q1), mass(a2), mass(qb)))
    end
    return terms
end

# -----------------------------------------------------------------------------
# Amplitudes
# -----------------------------------------------------------------------------

_pair_quantum_numbers(component) = (
    orbital_angular_momentum(component.basis.L_label),
    (component.basis.multiplicity - 1) ÷ 2,
)

"""
Helicity amplitudes of one pure component triple, without the mixing
coefficients: `Dict((M_A, M_B, M_C) => value)` for B along +z.
"""
function _pair_component_helicities(
    operator::PairCreation3P0, grid::_PairGrid, P::Float64,
    parent, daughter_b, daughter_c, radials::NTuple{3,Any}, JA::Int, JB::Int, JC::Int,
)
    LA, SA = _pair_quantum_numbers(parent)
    LB, SB = _pair_quantum_numbers(daughter_b)
    LC, SC = _pair_quantum_numbers(daughter_c)
    helicities = Dict{NTuple{3,Int},ComplexF64}(
        (MA, MB, MC) => zero(ComplexF64) for MA in -JA:JA for MB in -JB:JB for MC in -JC:JC
    )
    terms = _pair_flavor_terms(operator, parent, daughter_b, daughter_c)
    isempty(terms) && return helicities
    solid = [
        [grid.p[i] * _ylm_azimuth0(1, m, grid.x[j]) for i in eachindex(grid.p), j in eachindex(grid.x)]
        for m in -1:1
    ]
    integrals = Dict{NTuple{5,Int},ComplexF64}()
    for (diagram, weight, m1, m2, m3) in terms
        shifts = diagram == 1 ?
            (1.0, m3 / (m1 + m3), m3 / (m2 + m3)) :
            (-1.0, -m3 / (m2 + m3), -m3 / (m1 + m3))
        RA, YA = _pair_shifted_wave(grid, radials[1], LA, shifts[1], P)
        RB, YB = _pair_shifted_wave(grid, radials[2], LB, shifts[2], P)
        RC, YC = _pair_shifted_wave(grid, radials[3], LC, shifts[3], P)
        base = grid.weight .* RA .* conj.(RB) .* conj.(RC)
        for m in -1:1
            b1 = base .* solid[m+2]
            for MLA in -LA:LA, MLB in -LB:LB
                MLC = m + MLA - MLB
                abs(MLC) <= LC || continue
                value = sum(b1 .* YA[MLA+LA+1] .* YB[MLB+LB+1] .* YC[MLC+LC+1])
                key = (diagram, MLA, MLB, MLC, m)
                integrals[key] = get(integrals, key, zero(ComplexF64)) +
                                 sqrt(96pi) * weight * value
            end
        end
    end
    for MJA in -JA:JA, MJB in -JB:JB, MJC in -JC:JC
        total = zero(ComplexF64)
        for MSA in -SA:SA
            MLA = MJA - MSA
            abs(MLA) <= LA || continue
            cA = CG(LA, MLA, SA, MSA, JA, MJA)
            iszero(cA) && continue
            for MSB in -SB:SB
                MLB = MJB - MSB
                abs(MLB) <= LB || continue
                cB = CG(LB, MLB, SB, MSB, JB, MJB)
                iszero(cB) && continue
                for MSC in -SC:SC
                    MLC = MJC - MSC
                    abs(MLC) <= LC || continue
                    cC = CG(LC, MLC, SC, MSC, JC, MJC)
                    iszero(cC) && continue
                    for m in -1:1, diagram in 1:2
                        I = get(integrals, (diagram, MLA, MLB, MLC, m), zero(ComplexF64))
                        iszero(I) && continue
                        spin = _pair_spin_overlap(diagram, SA, MSA, SB, MSB, SC, MSC, m)
                        total += cA * cB * cC * CG(1, m, 1, -m, 0, 0) * spin * I
                    end
                end
            end
        end
        helicities[(MJA, MJB, MJC)] = operator.gamma * total
    end
    return helicities
end

"""Jacob--Wick projection, GM15 Eq. (A14)."""
function _pair_partial_wave(helicities, wave::PartialWave, JA::Int, JB::Int, JC::Int)
    L, S = wave.relative_L, wave.channel_spin
    total = zero(ComplexF64)
    for MJB in -JB:JB, MJC in -JC:JC
        MJA = MJB + MJC
        abs(MJA) <= JA || continue
        total += CG(L, 0, S, MJA, JA, MJA) * CG(JB, MJB, JC, MJC, S, MJA) *
                 helicities[(MJA, MJB, MJC)]
    end
    return sqrt(4pi * (2L + 1)) / (2JA + 1) * total
end

function _validate_transition(
    final::TwoMesonChannel{<:PhysicalState,<:PhysicalState},
    ::PairCreation3P0,
    initial::PhysicalState,
)
    for state in (initial, final.first, final.second), component in state.components
        _pure_flavor(component)
    end
    return nothing
end

function _validate_transition(
    final::TwoMesonChannel,
    ::PairCreation3P0,
    initial::TransitionState,
)
    states = (initial, final.first, final.second)
    unresolved = findfirst(state -> !(state isa PhysicalState), states)
    state = isnothing(unresolved) ? initial : states[unresolved]
    throw(ArgumentError(
        "PairCreation3P0 requires resolved PhysicalState inputs; " *
        "`$(state.label)` is a $(nameof(typeof(state)))",
    ))
end

matrix_element(final::TwoMesonChannel{<:PhysicalState,<:PhysicalState},
               operator::PairCreation3P0, initial::PhysicalState) =
    _pair_creation_matrix_element(final, operator, initial, _on_shell_momentum(final, initial))

function mass_correction_factor(final::TwoMesonChannel{<:PhysicalState,<:PhysicalState},
                                operator::PairCreation3P0, initial::PhysicalState;
                                target_momentum::Number, partial_wave::PartialWave)
    reference = matrix_element(final, operator, initial)
    target = _pair_creation_matrix_element(final, operator, initial, target_momentum)
    return _correction_ratio(target[partial_wave], reference[partial_wave])
end

function _pair_creation_matrix_element(
    final::TwoMesonChannel{<:PhysicalState,<:PhysicalState},
    operator::PairCreation3P0,
    initial::PhysicalState,
    momentum::Number,
)
    _validate_transition(final, operator, initial)
    q = _validated_momentum(momentum)
    q isa Real || throw(ArgumentError("PairCreation3P0 needs a real decay momentum"))
    P = Float64(q)
    JA, JB, JC = initial.J, final.first.J, final.second.J
    allowed = Tuple(allowed_partial_waves(final, initial))
    grid = _pair_grid(operator)
    radial(state) = [_pair_momentum_wave(component) for component in state.components]
    radA, radB, radC = radial(initial), radial(final.first), radial(final.second)

    helicity_total = Dict{NTuple{3,Int},ComplexF64}(
        (MA, MB, MC) => zero(ComplexF64) for MA in -JA:JA for MB in -JB:JB for MC in -JC:JC
    )
    wave_values = zeros(ComplexF64, length(allowed))
    terms = TransitionTerm[]
    for (ia, parent) in enumerate(initial.components),
        (ib, daughter_b) in enumerate(final.first.components),
        (ic, daughter_c) in enumerate(final.second.components)

        mixing = parent.coefficient * conj(daughter_b.coefficient) * conj(daughter_c.coefficient)
        iszero(mixing) && continue
        pure = _pair_component_helicities(
            operator, grid, P, parent, daughter_b, daughter_c,
            (radA[ia], radB[ib], radC[ic]), JA, JB, JC,
        )
        for (key, value) in pure
            helicity_total[key] += mixing * value
        end
        for (index, wave) in enumerate(allowed)
            value = _pair_partial_wave(pure, wave, JA, JB, JC)
            contribution = mixing * value
            wave_values[index] += contribution
            T = ComplexF64
            push!(terms, TransitionTerm(
                "$(parent.basis.label) -> $(daughter_b.basis.label) + $(daughter_c.basis.label), " *
                "(L,S)=($(wave.relative_L),$(wave.channel_spin))",
                T(mixing), one(T), T(value), T(contribution),
                (
                    source = :GM2015_AppendixA,
                    parent = _basis_identity(parent.basis),
                    first = _basis_identity(daughter_b.basis),
                    second = _basis_identity(daughter_c.basis),
                    partial_wave = wave,
                ),
            ))
        end
    end

    helicity = Tuple(
        (MA, MB, MC) => helicity_total[(MA, MB, MC)]
        for MA in -JA:JA for MB in -JB:JB for MC in -JC:JC
    )
    partial_wave_amplitudes = Tuple(wave => value for (wave, value) in zip(allowed, wave_values))
    provenance = (
        backend = :pair_creation_3P0,
        source = (:GM2015_AppendixA,),
        helicity_frame = :first_daughter_along_z,
        identical_daughters = _same_external_state(final.first, final.second),
        quadrature = (np = operator.np, nx = operator.nx, pmax_GeV = operator.pmax),
        amplitude_units = Symbol("GeV^-1/2"),
        width_units = :MeV,
    )
    return TransitionAmplitude(
        operator, initial, final, q, PairCreationNormalization(),
        helicity, partial_wave_amplitudes, Tuple(terms), provenance,
    )
end

function _pair_phase_space(operator::PairCreation3P0, A, B, C, P)
    rule = operator.phase_space
    rule === :relativistic &&
        return sqrt(B.mass_GeV^2 + P^2) * sqrt(C.mass_GeV^2 + P^2) / A.mass_GeV
    rule === :nonrelativistic && return B.mass_GeV * C.mass_GeV / A.mass_GeV
    return rule(A, B, C, P)
end

function partial_width(
    ::PairCreationNormalization,
    amplitude::TransitionAmplitude{<:PairCreation3P0},
)
    P = amplitude.momentum_GeV
    P isa Real && P >= 0 || throw(ArgumentError(
        "a decay width is defined only for real non-negative momentum",
    ))
    final = amplitude.final
    symmetry = amplitude.provenance.identical_daughters ? 0.5 : 1.0
    phase_space = _pair_phase_space(
        amplitude.operator, amplitude.initial, final.first, final.second, P,
    )
    return 1000 * 2pi * P * symmetry * phase_space *
           sum(abs2(last(item)) for item in amplitude.partial_wave_amplitudes; init = 0.0)
end
