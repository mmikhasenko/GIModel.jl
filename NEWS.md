# News

## v0.6.0 (unreleased)

### Breaking

- Internal names are no longer exported; use them as `GIModel.name`:
  stage types (`CentralPotentialPath`, `MomentumIntegralSmearing`,
  `SectorComputation`), mixing internals (`AntisymmetricSpinOrbit`,
  `TensorMixing`, `IsoscalarAnnihilation`, `same_j_mixing`,
  `tensor_mixing_components`, `isoscalar_annihilation_block`,
  `isoscalar_general_s1_solution`, `pseudoscalar_annihilation_basis_input`,
  `fix_annihilation_phase`, `fix_annihilation_phase!`), fine-structure kernels
  (`fine_structure_grid_operator`, `fine_structure_radial_kernels`,
  `radial_cross_expect_udr`), momentum-wave types (`MomentumWave`,
  `MeshMomentumWave`, `OscillatorMomentumWave`, `mock_momentum_wave`) and
  `physical_transition_amplitude`.

### Changed

- The working notes in `docs/*.md` were removed; their current content is in
  the documentation site.

## v0.5.0 (2026-12-12)

**First release whose defaults depart from GI 1985.** To keep the 1985
prescription, pass `electric_exponent = 0.5` or use v0.4.2.

### Changed

- **`PhotonEmission` no longer smears electric moments by default**
  (`electric_exponent = 0`, was 0.5). GI 1985 fitted 0.5 to A₂ → πγ with
  spin-flip denominators that were √2 too small. Against 17 measured radiative
  widths (PDG 2026), heavy quarkonium disfavours 0.5 (χ² 126 against 54 at 0) and
  no single exponent fits the light mesons (`GIPaper/checks/audit_radiative_exponent.jl`).
  The data do not single out 0: χ² keeps falling below it, where the factor has no
  meaning. 0 applies no fitted factor and is what Godfrey's later GI-model papers
  use. Charmonium E1 widths rise by about 15%. The GI 1985 Table VI audit sets 0.5
  explicitly and is unchanged. Without any fitted factor, `MultipolePhotonEmission`
  describes the light spin-flip widths within 2σ (a₂ → πγ +1.5σ, K₂*⁺ → K⁺γ +0.9σ).
  ([#28](https://github.com/mmikhasenko/GIModel.jl/issues/28))

- **The paper's analytic strong-decay model moved to GIPaper.** The closed-form
  Table IV/V model (`StrongDecayModel`, `calibrate_strong_decay_model`,
  `DecayChannel`, `decay_amplitude`, `spatial_overlap`, `reduced_decay_amplitude`,
  `strong_decay_amplitude`, `decay_momentum`, `TableIVPolynomial`, `LeadingS0`,
  `STRONG_DECAY_DEFAULTS`) is now in `GIPaper/src/sho_strong_decays.jl` and
  exported by GIPaper. QuarkModelTransitions keeps one route: an operator applied
  to the wavefunctions of the supplied states. Its wave-free `ReferenceState`,
  the `TableVReference` operator, `GITableVNormalization`, `MesonMasses`,
  `meson_mass` and `reduced_matrix_element` are removed; none were exported.
  Angular bookkeeping without a solved state uses the internal
  `SpinParityState(label, J, parity)`. Table V numbers are unchanged
  (the report is byte-identical).
- A GIPaper test checks that the analytic model is the single-oscillator limit
  of `PseudoscalarEmission`: on states from `central_spectrum` with
  `OscillatorSolver(nbasis = 1, beta_grid = [0.40], converge = false)` and
  `A = (g + h/4)β`, `S0 = 3hβ`, the native amplitudes of ρ → ππ, b₁ → ωπ,
  a₁ → ρπ, a₂ → ρπ and f₂ → ππ agree with the `TableIVPolynomial()` closed
  forms to 1e-9 after the isospin sum. `LeadingS0()` and the shared strength for
  the `A'`, `A''`, `A0` classes are simplifications of the amplitude algebra
  and have no wavefunction counterpart.

### Fixed

- `PhotonEmission` now explains why it rejects a mixed state. A spectrum state
  lists every basis state of its sector, so b₁ carries a ³P₁ component with
  coefficient exactly 0; that component needs the spin-flip kernel and b₁ → πγ
  failed with a bare "incompatible photon-transition classes". The error now lists
  each component, its coefficient and its kernel or the reason it has none, and
  points to `MultipolePhotonEmission`. Where some components have a kernel it also
  says how to evaluate them individually (`state.components`), which is an
  approximation.

## v0.4.2 (2026-11-04)

### Fixed

- **Singlet E1 rates were 18× too large.** `e1_angular_coefficient` gave
  ¹P₁ → ¹S₀ an angular factor of √2 instead of 1/3. E1 does not act on spin, so
  the singlet factor equals the triplet ³P_J → ³S₁ one. This affects every
  singlet E1 width from `PhotonEmission`: h_c → η_c γ drops from 5.7 MeV to
  about 0.32 MeV, and the same applies to h_b, b₁ and h₁. The √2 came from the
  1985 Table VI row B → πγ = (√2 q/3) E1^u, which is inconsistent with the
  paper's own A₂ → ργ = (q/9) E1^u. The GIPaper Table VI audit now gives
  +0.149 for B → πγ against the printed +0.63 and explains the difference.
  ([#16](https://github.com/mmikhasenko/GIModel.jl/pull/16))
- **E1 widths ignored the quark masses for unequal-mass mesons.** Each quark's
  charge entered the E1 dipole with weight ½. The dipole is measured from the
  centre of mass, so the weight is m_j/(m_i+m_j). This affects every heavy-light,
  B_c and kaon E1 width. For example, B⁺(1³P₂) → B*⁺γ goes from 0.4 to 133 keV
  and D_s(1³P₂) → D_s*γ from 45 to 4 keV. Quarkonium and the GI 1985 Table VI
  audit are unchanged. With the m/E exponent off, the widths now match
  Godfrey's later GI-model papers on D, D_s, B and B_c to within 1.2%
  (`GIPaper/checks/audit_heavy_light_e1.jl`).
  ([#24](https://github.com/mmikhasenko/GIModel.jl/issues/24))
- **Spin-flip photon rates were 2× too large.** The ³P₂ → ¹S₀ (M2) and
  ³P₁ → ¹S₀ (E1) kernels used GI 1985's denominators √60 m and 6m. The
  magnetization current gives √120 m and √72 m. The same operator, evaluated by
  the new `MultipolePhotonEmission`, reproduces the standard M1 and E1 widths and
  the Karl–Meshkov–Rosner M2/E1 ratios, and the CLEO and BESIII M2 fractions in
  charmonium prefer it to the √2-larger normalization (χ² 20 against 38 for 8
  measurements). Each emitter also gets its centre-of-mass weight 2m_j/(m_i+m_j),
  as for E1. In the GI paper audit, A₂ → πγ and A₁ → πγ drop by 1/√2 and
  K*(1420) → Kγ by 0.82. GI fitted their m/E exponent to A₂ → πγ, so that fit
  absorbed the factor. ([#27](https://github.com/mmikhasenko/GIModel.jl/issues/27))
- The internal spherical Bessel function lost relative precision for orders
  l ≥ 9 at small arguments and overflowed at l ≥ 17. No published number changes.

### Added

- `MultipolePhotonEmission`: photon emission from the quark convection and spin
  currents, exact in the photon momentum and resolved into every multipole
  (E1, M1, E2, M2, E3, …). It handles any orbital angular momentum and mixed
  states, including the ³S₁–³D₁ admixtures that `PhotonEmission` rejects.
  `multipole_fractions` returns the normalized amplitudes measured in
  χ_cJ → J/ψγ and ψ(2S) → γχ_cJ. New GIPaper check
  `audit_charmonium_multipoles.jl` compares them with CLEO and BESIII.
  It is opt-in: `PhotonEmission` remains the default operator, and adding
  `MultipolePhotonEmission` changes none of its values.
  ([#27](https://github.com/mmikhasenko/GIModel.jl/issues/27))
- Inverse singlet E1 transitions (¹S₀ → ¹P₁) are supported. Before, they threw
  an error.

### Changed

- Photon angular factors are derived from L⊗S coupling instead of being
  transcribed from the paper's Table VI. The E1 coefficients and the J
  dependence of the spin-flip denominators (√60 m, 6 m) now come from the same
  Clebsch–Gordan and spin algebra as strong decays. No computed value changes.
  The overall spin-flip normalization kept the GI constant, corrected in #27
  above. ([#19](https://github.com/mmikhasenko/GIModel.jl/pull/19))

## v0.4.1 (2026-09-29)

- Agent skill for using GIModel.jl (`skills/gimodel`).
  ([#14](https://github.com/mmikhasenko/GIModel.jl/pull/14))
- Removed scratch notebooks and a stale tutorial copy.
  ([#15](https://github.com/mmikhasenko/GIModel.jl/pull/15))

## v0.4.0 (2026-09-29)

First public release. See the
[release notes](https://github.com/mmikhasenko/GIModel.jl/releases/tag/v0.4.0).
