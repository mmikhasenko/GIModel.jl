# The analytic SHO model (src/sho_strong_decays.jl) is the closed form of the
# native Eq. (19) calculation evaluated on single oscillator functions of one
# common beta. This test builds those functions with GIModel itself
# (`central_spectrum` with a one-function oscillator basis at fixed beta),
# evaluates `PseudoscalarEmission`, and compares with the exact Table IV
# expressions (`TableIVPolynomial`). It is a numerical identity, not a fit.
#
# Two conventions are fixed here:
# - The couplings follow from A = (g + h/4) beta and S0 = 3 h beta.
# - A Table V amplitude is the isospin-summed width amplitude, so the native
#   charge modes of each row are added in quadrature. Phases differ by
#   external-state conventions (native amplitudes come out real or imaginary),
#   so magnitudes are compared.
#
# The paper's numeric column additionally uses `LeadingS0` and the
# A' ~ A'' ~ A0 ~ A convention; those are not limits of any wavefunction and
# are not tested here.

@testset "Analytic SHO model = native Eq. (19) at nbasis = 1" begin
    params, mq = load_parameters_and_quark_masses(model_parameters_path())
    beta = 0.40
    solver = OscillatorSolver(nbasis = 1, beta_grid = [beta], converge = false,
        nlevels_per_channel = 1)

    function single_oscillator(q1, q2, basis, label, mass)
        spectrum = central_spectrum(params, Meson(mq, q1, q2); levels = [basis], solver)
        state = physical_state(spectrum, basis)
        @test only(state.components).wave.coefficients == [1.0]
        @test only(state.components).wave.beta == beta
        return PhysicalState(label, mass, collect(state.components))
    end
    function isospin_neutral(basis, label, mass, cu, cd)
        components = [
            (basis = c.basis, coefficient = k * c.coefficient, wave = c.wave)
            for (state, k) in ((single_oscillator(:u, :u, basis, label, mass), cu),
                               (single_oscillator(:d, :d, basis, label, mass), cd))
            for c in state.components
        ]
        return PhysicalState(label, mass, components)
    end

    model = StrongDecayModel(1.3, 2.7, beta)
    h = model.S0 / (3beta)
    g = model.A / beta - h / 4
    operator = PseudoscalarEmission(g, h, mq)

    S1_0, S3_1 = BasisState(1, "S", 1, 0), BasisState(1, "S", 3, 1)
    P1_1, P3_1, P3_2 = BasisState(1, "P", 1, 1), BasisState(1, "P", 3, 1), BasisState(1, "P", 3, 2)
    s = inv(sqrt(2.0))
    pi_plus = single_oscillator(:u, :d, S1_0, "pi+", 0.14)
    pi_minus = single_oscillator(:d, :u, S1_0, "pi-", 0.14)
    pi_zero = isospin_neutral(S1_0, "pi0", 0.14, s, -s)
    rho_plus = single_oscillator(:u, :d, S3_1, "rho+", 0.77)
    rho_zero = isospin_neutral(S3_1, "rho0", 0.77, s, -s)
    omega = isospin_neutral(S3_1, "omega", 0.78, s, s)

    # Native width amplitude of one partial wave L, summed over charge modes,
    # in the Table V normalization sqrt(1000 q / (2 pi (2J + 1))) |H_L|.
    function native_amplitude(parent, modes, L)
        total = 0.0
        q = NaN
        for (first, second) in modes
            amplitude = matrix_element(TwoMesonChannel(first, second), operator, parent)
            q = amplitude.momentum_GeV
            waves = [w for w in partial_waves(amplitude) if w.relative_L == L]
            total += sum(abs2(amplitude[w]) for w in waves) *
                     1000q / (2pi * (2parent.J + 1))
        end
        return sqrt(total), q
    end

    rows = [
        ("rho -> pi pi", isospin_neutral(S3_1, "rho0", 0.77, s, -s),
            [(pi_plus, pi_minus)], [(1, sqrt(4 / 3), :A)]),
        ("B -> omega pi", single_oscillator(:u, :d, P1_1, "B+", 1.23),
            [(omega, pi_plus)], [(0, -sqrt(2 / 9), :S), (2, -sqrt(1 / 9), :A)]),
        ("A1 -> rho pi", single_oscillator(:u, :d, P3_1, "A1+", 1.23),
            [(rho_zero, pi_plus), (rho_plus, pi_zero)],
            [(0, sqrt(8 / 9), :S), (2, -sqrt(1 / 9), :A)]),
        ("A2 -> rho pi", single_oscillator(:u, :d, P3_2, "A2+", 1.32),
            [(rho_zero, pi_plus), (rho_plus, pi_zero)], [(2, -sqrt(1 / 5), :A)]),
        ("f -> pi pi", isospin_neutral(P3_2, "f", 1.27, s, s),
            [(pi_plus, pi_minus), (pi_zero, pi_zero)], [(2, -sqrt(1 / 10), :A)]),
    ]
    for (label, parent, modes, waves) in rows, (L, coefficient, class) in waves
        native, q = native_amplitude(parent, modes, L)
        channel = DecayChannel(parent.label, "d1", "d2", coefficient, class, L)
        analytic = decay_amplitude(model, channel, q; convention = TableIVPolynomial())
        @testset "$label, L = $L" begin
            @test native ≈ abs(analytic.total) rtol = 1e-9
        end
    end
end
