# Tests of the 3P0 pair-creation operator. The closed forms and the published
# anchors use assumed single-oscillator waves with each paper's own inputs; the
# last test set runs on solved GI waves.

include(joinpath(@__DIR__, "data", "pair_creation_references.jl"))

const _L_LABELS = ("S", "P", "D", "F")

"""Single-oscillator wave with `nodes` radial nodes (assumed, not a GI solve)."""
_sho(L, beta; nodes = 0) = OscillatorWave(L, beta, [n == nodes ? 1.0 : 0.0 for n in 0:nodes])

function _pure_state(label, mass, L, S, J, flavors, wave; coefficient = 1.0, n = 1)
    basis = BasisState(n, _L_LABELS[L+1], 2S + 1, J; flavors)
    return PhysicalState(label, mass, [(; basis, coefficient, wave)])
end

function _isospin_state(label, mass, L, S, J, terms, wave)
    components = [
        (basis = BasisState(1, _L_LABELS[L+1], 2S + 1, J; flavors), coefficient, wave)
        for (flavors, coefficient) in terms
    ]
    return PhysicalState(label, mass, components)
end

_pc_amplitude(final, operator, initial, P) =
    QuarkModelTransitions._pair_creation_matrix_element(final, operator, initial, P)

@testset "3P0 pair creation" begin
    QMT = QuarkModelTransitions

    @testset "GM15 (A13): diagram-2 spin overlap = (-1)^(1+SA+SB+SC) diagram 1" begin
        for SA in 0:1, SB in 0:1, SC in 0:1, MSA in -SA:SA, MSB in -SB:SB, MSC in -SC:SC, m in -1:1
            d1 = QMT._pair_spin_overlap(1, SA, MSA, SB, MSB, SC, MSC, m)
            d2 = QMT._pair_spin_overlap(2, SA, MSA, SB, MSB, SC, MSC, m)
            @test d2 ≈ (-1)^(1 + SA + SB + SC) * d1 atol = 1e-14
        end
    end

    @testset "SHO amplitudes equal the ABS / BCPS closed forms" begin
        # One diagram (A = u dbar, B = u sbar, C = s dbar, an s sbar pair) with the
        # singlet weight 1/sqrt(3) is P_LS/2 in the ABS normalization.
        beta, gamma = 0.4, 0.5
        mq = QuarkMassTable(f => 0.33 for f in ("u", "d", "s", "c", "b"))
        operator = PairCreation3P0(mq; gamma)
        S0, S1, P1 = _sho(0, beta), _sho(0, beta; nodes = 1), _sho(1, beta)
        A(label, J, L, S, wave; n = 1) = _pure_state(label, 1.0, L, S, J, (:u, :d), wave; n)
        B(L, S, J) = _pure_state("B", 0.3, L, S, J, (:u, :s), S0)
        C(L, S, J) = _pure_state("C", 0.3, L, S, J, (:s, :d), S0)
        pseudo_b, vector_b = B(0, 0, 0), B(0, 1, 1)
        pseudo_c, vector_c = C(0, 0, 0), C(0, 1, 1)
        groups = [
            (A("rho", 1, 0, 1, S0), pseudo_b, pseudo_c, [(1, 0) => :S3_to_S1S1_10]),
            (A("omega", 1, 0, 1, S0), vector_b, pseudo_c, [(1, 1) => :S3_to_S3S1_11]),
            (A("psi", 1, 0, 1, S0), vector_b, vector_c,
                [(1, 0) => :S3_to_S3S3_01, (1, 2) => :S3_to_S3S3_21]),
            (A("eta", 0, 0, 0, S0), vector_b, pseudo_c, [(1, 1) => :S1_to_S3S1_11]),
            (A("eta", 0, 0, 0, S0), vector_b, vector_c, [(1, 1) => :S1_to_S3S3_11]),
            (A("f2", 2, 1, 1, P1), pseudo_b, pseudo_c, [(2, 0) => :P3J2_to_S1S1_20]),
            (A("a2", 2, 1, 1, P1), vector_b, pseudo_c, [(2, 1) => :P3J2_to_S3S1_21]),
            (A("a1", 1, 1, 1, P1), vector_b, pseudo_c,
                [(0, 1) => :P3J1_to_S3S1_01, (2, 1) => :P3J1_to_S3S1_21]),
            (A("f0", 0, 1, 1, P1), pseudo_b, pseudo_c, [(0, 0) => :P3J0_to_S1S1_00]),
            (A("b1", 1, 1, 0, P1), vector_b, pseudo_c,
                [(0, 1) => :P1_to_S3S1_01, (2, 1) => :P1_to_S3S1_21]),
            (A("rho2S", 1, 0, 1, S1; n = 2), pseudo_b, pseudo_c, [(1, 0) => :S3_2S_to_S1S1_10]),
        ]
        for (initial, first, second, waves) in groups, x in (0.3, 0.9, 1.7)
            amplitude = _pc_amplitude(TwoMesonChannel(first, second), operator, initial, x * beta)
            LA = orbital_angular_momentum(only(initial.components).basis.L_label)
            # The momentum waves carry (-i)^L; the closed forms are real.
            phase = (-im)^LA
            ratios = ComplexF64[]
            for ((L, S), key) in waves
                M = amplitude[PartialWave(L, S)]
                reference = closed_form_amplitude(key, gamma, beta, x * beta)
                @test abs(2M) ≈ abs(reference) rtol = 1e-9
                push!(ratios, 2M / (phase * reference))
            end
            # Relative signs of the partial waves agree with the closed form.
            @test all(r -> r ≈ ratios[1], ratios)
            @test abs(imag(ratios[1])) < 1e-9
            # Waves absent from the closed form vanish (e.g. 5F1 in psi -> rho rho).
            listed = Set(PartialWave(L, S) for ((L, S), _) in waves)
            for wave in partial_waves(amplitude)
                wave in listed || @test abs(amplitude[wave]) < 1e-10
            end
        end
    end

    @testset "helicity amplitudes rebuilt from the partial waves" begin
        mq = QuarkMassTable("u" => 0.33, "d" => 0.33, "s" => 0.55, "c" => 1.5, "b" => 4.7)
        operator = PairCreation3P0(mq)
        wave_a = _sho(1, 0.5)
        initial = PhysicalState("B1", 5.78, [
            (basis = BasisState(1, "P", 1, 1; flavors = (:b, :u)), coefficient = cos(0.5), wave = wave_a),
            (basis = BasisState(1, "P", 3, 1; flavors = (:b, :u)), coefficient = sin(0.5), wave = wave_a),
        ])
        bstar = _pure_state("B*", 5.371, 0, 1, 1, (:b, :d), _sho(0, 0.54))
        rho = _pure_state("rho", 0.2, 0, 1, 1, (:d, :u), _sho(0, 0.4))
        amplitude = _pc_amplitude(TwoMesonChannel(bstar, rho), operator, initial, 0.5)
        helicity = Dict(amplitude.helicity)
        for MJA in -1:1, MJB in -1:1, MJC in -1:1
            MJB + MJC == MJA || continue
            rebuilt = sum(
                QMT.CG(w.relative_L, 0, w.channel_spin, MJA, 1, MJA) *
                QMT.CG(1, MJB, 1, MJC, w.channel_spin, MJA) *
                sqrt((2w.relative_L + 1) / (4pi)) * amplitude[w]
                for w in partial_waves(amplitude)
            )
            @test rebuilt ≈ helicity[(MJA, MJB, MJC)] atol = 1e-12
        end
        # The mixed parent is the coherent sum of its components.
        @test count(t -> t.provenance.partial_wave == PartialWave(0, 1), amplitude.terms) == 2
    end

    @testset "identical daughters, phase space and input validation" begin
        mq = QuarkMassTable(f => 0.33 for f in ("u", "d", "s", "c", "b"))
        operator = PairCreation3P0(mq; gamma = 0.4)
        S0, P1 = _sho(0, 0.4), _sho(1, 0.4)
        r2 = 1 / sqrt(2)
        f0 = _isospin_state("f0", 1.3, 1, 1, 0, [((:u, :u), r2), ((:d, :d), r2)], P1)
        pi_plus = _pure_state("pi+", 0.138, 0, 0, 0, (:u, :d), S0)
        pi_minus = _pure_state("pi-", 0.138, 0, 0, 0, (:d, :u), S0)
        pi_zero = _isospin_state("pi0", 0.138, 0, 0, 0, [((:u, :u), r2), ((:d, :d), -r2)], S0)
        charged = decay_width(TwoMesonChannel(pi_plus, pi_minus), operator, f0)
        neutral = decay_width(TwoMesonChannel(pi_zero, pi_zero), operator, f0)
        # Isoscalar -> pi pi: Gamma(pi+ pi-) = 2 Gamma(pi0 pi0), with S = 1/2 for pi0 pi0.
        @test charged ≈ 2neutral rtol = 1e-10
        @test matrix_element(TwoMesonChannel(pi_zero, pi_zero), operator, f0).provenance.identical_daughters

        nonrel = PairCreation3P0(mq; gamma = 0.4, phase_space = :nonrelativistic)
        amplitude = matrix_element(TwoMesonChannel(pi_plus, pi_minus), operator, f0)
        P = amplitude.momentum_GeV
        @test decay_width(TwoMesonChannel(pi_plus, pi_minus), nonrel, f0) ≈
              charged * 0.138^2 / (0.138^2 + P^2) rtol = 1e-10
        custom = PairCreation3P0(mq; gamma = 0.4, phase_space = (A, B, C, q) -> 1.0)
        @test decay_width(TwoMesonChannel(pi_plus, pi_minus), custom, f0) ≈
              charged * f0.mass_GeV / (0.138^2 + P^2) rtol = 1e-10
        # The amplitude is linear in gamma.
        double = PairCreation3P0(mq; gamma = 0.8)
        @test decay_width(TwoMesonChannel(pi_plus, pi_minus), double, f0) ≈ 4charged rtol = 1e-12
        # A suppressed s sbar pair does not enter a u/d pair channel.
        suppressed = PairCreation3P0(mq; gamma = 0.4,
            pair_weights = (u = 1 / sqrt(3), d = 1 / sqrt(3), s = 0.5 / sqrt(3)))
        @test decay_width(TwoMesonChannel(pi_plus, pi_minus), suppressed, f0) ≈ charged rtol = 1e-12

        ratio = mass_correction_factor(TwoMesonChannel(pi_plus, pi_minus), operator, f0;
            target_momentum = P, partial_wave = PartialWave(0, 0))
        @test ratio ≈ 1 rtol = 1e-12

        averaged = _pure_state("pi", 0.138, 0, 0, 0, (:q, :q), S0)
        @test_throws ArgumentError matrix_element(TwoMesonChannel(averaged, pi_minus), operator, f0)
        @test_throws ArgumentError PairCreation3P0(mq; phase_space = :other)
        @test_throws ArgumentError PairCreation3P0(mq; pair_weights = (t = 1.0,))
        @test decay_width(TwoMesonChannel(f0, pi_minus), operator, pi_plus) == 0.0
    end

    @testset "published-table anchors" begin
        # ABS 1996 Table 1: rho -> pi pi = 79 MeV (beta = 0.397 GeV, gamma = 0.506).
        S0 = _sho(0, 0.397)
        mq = QuarkMassTable(f => 0.33 for f in ("u", "d", "s", "c", "b"))
        abs96 = PairCreation3P0(mq; gamma = 0.506)
        r2 = 1 / sqrt(2)
        rho = _pure_state("rho+", 0.77, 0, 1, 1, (:u, :d), S0)
        pi_plus = _pure_state("pi+", 0.138, 0, 0, 0, (:u, :d), S0)
        pi_zero = _isospin_state("pi0", 0.138, 0, 0, 0, [((:u, :u), r2), ((:d, :d), -r2)], S0)
        @test decay_width(TwoMesonChannel(pi_plus, pi_zero), abs96, rho) ≈ 79 atol = 0.5

        # BBP 2003 Table S1: phi -> K Kbar = 2.5 MeV summed over K+K- and K0 K0bar;
        # the printed K+K- amplitude is 1P1 = -0.081 (beta = gamma = 0.4, equal masses).
        S0 = _sho(0, 0.4)
        bbp = PairCreation3P0(mq; gamma = 0.4)
        phi = _pure_state("phi", 1.019, 0, 1, 1, (:s, :s), S0; coefficient = -1.0)  # BBP: phi = -s sbar
        kaon(label, flavors) = _pure_state(label, 0.496, 0, 0, 0, flavors, S0)
        charged = matrix_element(TwoMesonChannel(kaon("K+", (:u, :s)), kaon("K-", (:s, :u))), bbp, phi)
        neutral = TwoMesonChannel(kaon("K0", (:d, :s)), kaon("K0bar", (:s, :d)))
        @test decay_width(charged) + decay_width(neutral, bbp, phi) ≈ 2.5 atol = 0.05
        @test real(charged[PartialWave(1, 0)]) ≈ -0.081 rtol = 0.01

        # BGS 2005 Table XII: psi(3770) -> D Dbar = 43 MeV, 1P1 = +0.1668 for both charge
        # channels (beta = 0.5 GeV, gamma = 0.4).
        mq = QuarkMassTable("u" => 0.33, "d" => 0.33, "s" => 0.55, "c" => 1.5, "b" => 4.7)
        bgs = PairCreation3P0(mq; gamma = 0.4)
        psi = _pure_state("psi(3770)", 3.770, 2, 1, 1, (:c, :c), _sho(2, 0.5))
        width, squared = 0.0, 0.0
        for light in (:u, :d)
            D = _pure_state("D", 1.867, 0, 0, 0, (:c, light), _sho(0, 0.5))
            Dbar = _pure_state("Dbar", 1.867, 0, 0, 0, (light, :c), _sho(0, 0.5))
            amplitude = matrix_element(TwoMesonChannel(D, Dbar), bgs, psi)
            width += decay_width(amplitude)
            squared += abs2(amplitude[PartialWave(1, 0)])
        end
        @test width ≈ 43 atol = 0.5
        @test sqrt(squared) ≈ 0.1668 atol = 1e-4

        # GMS 2016 Table VIII: B(1 3P2) -> B pi = 6.23 MeV, 1D2 = -0.0721i
        # (GI quark masses, beta_eff of each state, gamma = 0.4).
        mq = QuarkMassTable("u" => 0.22, "d" => 0.22, "s" => 0.419, "c" => 1.628, "b" => 4.977)
        gms = PairCreation3P0(mq; gamma = 0.4)
        B2 = _pure_state("B2", 5.797, 1, 1, 2, (:b, :u), _sho(1, 0.472))
        Bd = _pure_state("B0", 5.312, 0, 0, 0, (:b, :d), _sho(0, 0.580))
        Bu = _pure_state("B+", 5.312, 0, 0, 0, (:b, :u), _sho(0, 0.580))
        S0 = _sho(0, 0.4)
        pi_minus = _pure_state("pi-", 0.1388877, 0, 0, 0, (:d, :u), S0)
        pi_zero = _isospin_state("pi0", 0.1388877, 0, 0, 0, [((:u, :u), r2), ((:d, :d), -r2)], S0)
        a1 = matrix_element(TwoMesonChannel(Bd, pi_minus), gms, B2)
        a2 = matrix_element(TwoMesonChannel(Bu, pi_zero), gms, B2)
        @test decay_width(a1) + decay_width(a2) ≈ 6.23 rtol = 0.01
        D2 = PartialWave(2, 0)
        @test sqrt(abs2(a1[D2]) + abs2(a2[D2])) * sign(imag(a1[D2])) ≈ -0.0721 rtol = 0.01
        @test abs(real(a1[D2])) < 1e-12
    end

    @testset "rho -> pi pi on solved GI waves" begin
        params, masses = load_parameters_and_quark_masses(default_parameters_path())
        vector, pion = BasisState(1, "S", 3, 1), BasisState(1, "S", 1, 0)
        solver = FiniteDifferenceSolver(ngrid = 240, rmax = 24.0, nlevels_per_channel = 1)
        solve(q, qbar) = compute_spectrum(params, Meson(masses, q, qbar); levels = [vector, pion], solver)
        ud, uu, dd = solve(:u, :d), solve(:u, :u), solve(:d, :d)
        isospin(label, a, b, basis, sign) = PhysicalState(label,
            (physical_state(a, basis).mass_GeV + physical_state(b, basis).mass_GeV) / 2,
            [(basis = c.basis, coefficient = s * c.coefficient / sqrt(2), wave = c.wave)
             for (state, s) in ((physical_state(a, basis), 1), (physical_state(b, basis), sign))
             for c in state.components])
        rho_plus, pi_plus = physical_state(ud, vector), physical_state(ud, pion)
        pi_minus = physical_state(solve(:d, :u), pion)
        rho_zero = isospin("rho0", uu, dd, vector, -1)
        pi_zero = isospin("pi0", uu, dd, pion, -1)
        operator = PairCreation3P0(masses; gamma = 0.4)

        charged = matrix_element(TwoMesonChannel(pi_plus, pi_zero), operator, rho_plus)
        neutral = matrix_element(TwoMesonChannel(pi_plus, pi_minus), operator, rho_zero)
        @test partial_waves(charged) == [PartialWave(1, 0)]
        # Isospin: Gamma(rho+ -> pi+ pi0) = Gamma(rho0 -> pi+ pi-).
        @test decay_width(charged) ≈ decay_width(neutral) rtol = 1e-6
        # Regression on these GI waves and masses. The same waves through the
        # standalone research engine (Catmull-Rom on momentum_wave, 200 x 64 grid)
        # give the value below.
        @test decay_width(charged) ≈ PAIR_CREATION_GI_RHO_WIDTH_MEV rtol = 1e-4
        # The amplitude converges in the quadrature grid.
        fine = PairCreation3P0(masses; gamma = 0.4, np = 300, nx = 96, pmax = 8.0)
        @test decay_width(TwoMesonChannel(pi_plus, pi_zero), fine, rho_plus) ≈
              decay_width(charged) rtol = 1e-6
    end
end
