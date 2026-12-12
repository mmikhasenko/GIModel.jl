# GIPaper

Reference data and comparisons with Godfrey and Isgur (1985).
GIModel computes the spectra; `GIModel.QuarkModelTransitions` computes the
transition amplitudes. This package connects those calculations to paper rows.
It also holds one model of its own: the paper's analytic strong-decay model
for Tables IV–V (`src/sho_strong_decays.jl`).

- `data/`: paper spectra, tables, state assignments and comparison prescriptions.
  `later_godfrey_e1_widths.csv` holds E1 widths from Godfrey's later GI-model
  papers, the benchmark for unequal-mass E1 that the 1985 paper lacks;
  `charmonium_multipole_fractions.csv` the CLEO and BESIII M2/E3 fractions and
  `measured_radiative_widths.csv` PDG 2026 radiative widths.
  `mass_inputs/` records pinned experimental masses for decay kinematics;
  `provenance/` preserves the original transcription notes and source records.
- `src/`: Julia readers, paper-specific state matching, and the analytic
  strong-decay model.
- `checks/`: direct comparisons for spectra, mixing and Tables III, V, VI and VII.
- `reports/`: recorded comparison results, including known discrepancies.
- `test/runtests.jl`: a small reference-data and numerical smoke test, the
  analytic-model tests, and the check that the analytic model agrees with the
  native operator in its limit.

Use Julia 1.11 or later. From the repository root:

```sh
julia --project=GIPaper -e 'using Pkg; Pkg.instantiate(); Pkg.test()'
julia GIPaper/checks/run_all_spectrum_checks.jl
julia GIPaper/checks/audit_table_iii_mixings.jl
julia GIPaper/checks/audit_mixing_angles.jl
julia GIPaper/checks/reproduce_table_v.jl
julia GIPaper/checks/audit_table_vi_photon_decays.jl
julia GIPaper/checks/audit_heavy_light_e1.jl
julia GIPaper/checks/audit_charmonium_multipoles.jl
julia GIPaper/checks/audit_radiative_exponent.jl
julia GIPaper/checks/audit_table_vii.jl
```

Paper comparisons use `OscillatorSolver()`, following the original
investigation. This is independent of GIModel's faster finite-difference
default for general calculations. `compare_reference` defaults to HO; an
explicit FD solver or legacy mesh keywords select an independent cross-check.
Report headers must name the solver actually used. Existing FD reports remain
historical cross-checks until regenerated with HO.

Each comparison writes its results under `reports/`. These are comparisons,
not a claim that every paper value is reproduced: residuals, unavailable inputs
and historical conventions remain explicit. The full checks can take longer
than the small package test suite. Reports retained from earlier audits are
historical snapshots until regenerated.

## The analytic strong-decay model

For Table V the paper gives every meson one harmonic-oscillator function with a
common `beta = 0.40 GeV`. The Eq. (19) amplitudes then have closed forms: a
flavor-spin coefficient `c`, a Table IV reduced amplitude `X(q/beta)` built
from two strengths `A = (g + h/4) beta` and `S0 = 3 h beta`, and a Gaussian
overlap. `sho_strong_decays.jl` implements those expressions:
`StrongDecayModel`, `calibrate_strong_decay_model`, `DecayChannel` (built from
the canonical CSV by `load_table_v`) and `decay_amplitude`. It takes no GIModel
states or wavefunctions and does not plug into `matrix_element`.

It is the closed form of the general calculation, not a different physics
model. With single-oscillator states from GIModel (`central_spectrum` with
`OscillatorSolver(nbasis = 1, beta_grid = [0.40], converge = false)`),
`PseudoscalarEmission` reproduces the `TableIVPolynomial()` expressions;
`test/sho_native_limit.jl` checks that to quadrature precision. Two further
simplifications behind the paper's numeric column exist only here: `LeadingS0()`
keeps the constant `S0` of the structure-dependent classes, and the classes
`A'`, `A''` and `A0` share the fitted `A`.

```julia
using GIPaper
model = calibrate_strong_decay_model(0.362, 0.347; convention = LeadingS0())
rho = DecayChannel("rho", "pi", "pi", sqrt(4/3), :A, 1)
amplitude = decay_amplitude(model, rho, 0.362)  # MeV^(1/2); width = abs2(amplitude.total)
```

## Data and prescriptions

Paper numbers and their qualifiers live in the data files. Each reference row
names its `quark_content` (`c cbar`, or `c ubar; c dbar` for a heavy-light
doublet); `reference_meson` resolves it into a GIModel `Meson` and fails on
unknown or ambiguous content. Table-specific
calibration and mixing choices live in `data/table_policy.toml`. Model
parameters come from `GIModel.default_parameters_path()`; the transcribed
Table II file records the paper, not a separate solver configuration.

Extraction, plotting, publication generation and exploratory studies are no
longer maintained here. Their previous versions remain in Git history.
