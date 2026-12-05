@testset "GI Eq. (19) native S-wave spatial integrals" begin
    mq = QuarkMassTable("u" => 0.22, "d" => 0.22, "c" => 1.7)
    operator = PseudoscalarEmission(0.73, -0.28, mq)

    qtop = QuarkModelTransitions._QuarkEmission()
    atop = QuarkModelTransitions._AntiquarkEmission()
    @test QuarkModelTransitions._eq19_momentum_fraction(operator, qtop, (:u, :d)) == 0.5
    @test QuarkModelTransitions._eq19_momentum_fraction(operator, qtop, (:c, :d)) ≈
          mq["d"] / (mq["c"] + mq["d"])
    @test QuarkModelTransitions._eq19_momentum_fraction(operator, atop, (:c, :d)) ≈
          mq["c"] / (mq["c"] + mq["d"])

    beta = 0.4
    q = 0.31
    wave = OscillatorWave(0, beta, [1.0])
    direct_q = QuarkModelTransitions._Eq19OrbitalLabel(
        QuarkModelTransitions._DirectPseudoscalarPiece(), qtop, 0, -1,
    )
    direct_qbar = QuarkModelTransitions._Eq19OrbitalLabel(
        QuarkModelTransitions._DirectPseudoscalarPiece(), atop, 0, 1,
    )
    recoil_q = QuarkModelTransitions._Eq19OrbitalLabel(
        QuarkModelTransitions._RecoilPseudoscalarPiece(), qtop, 0, -1,
    )
    recoil_qbar = QuarkModelTransitions._Eq19OrbitalLabel(
        QuarkModelTransitions._RecoilPseudoscalarPiece(), atop, 0, 1,
    )
    gaussian = exp(-q^2 / (16beta^2))
    direct_expected = operator.g * q * gaussian
    recoil_magnitude = operator.h * q * gaussian / 4
    s_label(label) = QuarkModelTransitions._SpectroscopicOrbitalLabel(
        label, 0, 0, 0, 0,
    )
    spatial(label, momentum=q) = QuarkModelTransitions._eq19_spatial_integral(
        operator, s_label(label), wave, wave, momentum, (:u, :d),
    )
    @test spatial(direct_q) ≈ direct_expected rtol = 1e-10
    @test spatial(direct_qbar) ≈ direct_expected rtol = 1e-10
    @test spatial(recoil_q) ≈ recoil_magnitude rtol = 1e-10
    @test spatial(recoil_qbar) ≈ -recoil_magnitude rtol = 1e-10

    # With the rho -> pi pi coefficients [-1,-1,-1,+1], the
    # numerical columns reduce to -2*q*F*(g+h/4), i.e. Table IV's A relation.
    combined = -spatial(direct_q) - spatial(direct_qbar) - spatial(recoil_q) +
               spatial(recoil_qbar)
    @test combined ≈ -2q * gaussian * (operator.g + operator.h / 4) rtol = 1e-10

    rho = BasisState(1, "S", 3, 1; label = "rho", flavors = (:u, :u))
    pi = BasisState(1, "S", 1, 0; label = "pi", flavors = (:d, :u))
    decomposition = QuarkModelTransitions._eq19_angular_decomposition(
        pi,
        rho,
        QuarkModelTransitions._appendix_b_flavor(:pi_minus),
        QuarkModelTransitions._appendix_b_flavor(:pi_plus),
        QuarkModelTransitions._appendix_b_flavor(:pi_zero),
    )
    evaluated = QuarkModelTransitions._eq19_wave_amplitude(
        operator, decomposition, wave, wave, q, (:u, :d),
    )
    @test only(evaluated.helicity).second ≈ combined rtol = 1e-10
    @test only(evaluated.partial_waves).second ≈ combined rtol = 1e-10

    complex_q = 0.17 + 0.08im
    complex_gaussian = exp(-complex_q^2 / (16beta^2))
    @test spatial(direct_q, complex_q) ≈
          operator.g * complex_q * complex_gaussian rtol = 1e-9

    # A sampled native mesh follows the analytic SHO result and exercises the
    # independent finite-difference derivative implementation.
    r = collect(range(0.01, 30.0; step = 0.01))
    mesh = sample_wave(wave, r)
    mesh_spatial(label) = QuarkModelTransitions._eq19_spatial_integral(
        operator, s_label(label), mesh, mesh, q, (:u, :d),
    )
    @test mesh_spatial(direct_q) ≈ direct_expected rtol = 2e-5
    @test mesh_spatial(recoil_q) ≈ recoil_magnitude rtol = 2e-5

    transverse = QuarkModelTransitions._Eq19OrbitalLabel(
        QuarkModelTransitions._RecoilPseudoscalarPiece(), qtop, 1, -1,
    )
    @test spatial(transverse) == 0
end

@testset "Public native Eq. (19) transition" begin
    mq = QuarkMassTable(
        "u" => 0.22, "d" => 0.22, "q" => 0.22, "s" => 0.419,
    )
    operator = PseudoscalarEmission(0.7, 0.3, mq)
    s_wave = OscillatorWave(0, 0.4, [1.0])
    p_wave = OscillatorWave(1, 0.4, [1.0])

    a1 = PhysicalState("a1+", 1.60, [(
        basis = BasisState(1, "P", 3, 1; label = "a1+", flavors = (:u, :d)),
        coefficient = 1.0,
        wave = p_wave,
    )])
    rho = PhysicalState("rho0-u", 0.77, [(
        basis = BasisState(1, "S", 3, 1; label = "rho0-u", flavors = (:u, :u)),
        coefficient = 1.0,
        wave = s_wave,
    )])
    pion = PhysicalState("pi+", 0.14, [(
        basis = BasisState(1, "S", 1, 0; label = "pi+", flavors = (:u, :d)),
        coefficient = 1.0,
        wave = s_wave,
    )])
    final = TwoMesonChannel(rho, pion)
    amplitude = matrix_element(final, operator, a1)

    M, m1, m2 = a1.mass_GeV, rho.mass_GeV, pion.mass_GeV
    @test amplitude.momentum_GeV ≈ sqrt((M^2 - (m1 + m2)^2) * (M^2 - (m1 - m2)^2)) / (2M)
    for wave in partial_waves(amplitude), q in (0.31,0.1im)
        correction = mass_correction_factor(final,operator,a1; target_momentum=q,partial_wave=wave)
        target = QuarkModelTransitions._pseudoscalar_matrix_element(final,operator,a1,q)
        @test correction*amplitude[wave] ≈ target[wave]
        if q isa Real
            target_mass = sqrt(rho.mass_GeV^2+q^2)+sqrt(pion.mass_GeV^2+q^2)
            shifted = PhysicalState(a1.label,target_mass,a1.components)
            @test correction*amplitude[wave] ≈ matrix_element(final,operator,shifted)[wave]
        end
        @test mass_correction_factor(final,operator,a1;
            target_momentum=amplitude.momentum_GeV,partial_wave=wave) ≈ 1
    end
    @test partial_waves(amplitude) == [PartialWave(0, 1), PartialWave(2, 1)]
    expected_width = 1000 * amplitude.momentum_GeV / (2pi * 3) *
                     sum(abs2(last(item)) for item in amplitude.partial_wave_amplitudes)
    @test decay_width(amplitude) ≈ expected_width

    # Native physical-state composition is coherent: two algebraically equal
    # parent components interfere at amplitude level, not as averaged widths.
    mixed_parent(sign) = PhysicalState("mixed-a1", 1.60, [
        (
            basis = BasisState(n, "P", 3, 1;
                label = "a1-$n", flavors = (:u, :d)),
            coefficient = (n == 1 ? 1.0 : sign) / sqrt(2),
            wave = p_wave,
        ) for n in 1:2
    ])
    constructive = matrix_element(
        final, operator, mixed_parent(1.0),
    )
    destructive = matrix_element(
        final, operator, mixed_parent(-1.0),
    )
    @test all(
        last(constructive.partial_wave_amplitudes[i]) ≈
        sqrt(2) * last(amplitude.partial_wave_amplitudes[i])
        for i in eachindex(amplitude.partial_wave_amplitudes)
    )
    @test all(
        isapprox(last(item), 0.0; atol = 1e-13)
        for item in destructive.partial_wave_amplitudes
    )
    @test decay_width(constructive) ≈ 2 * decay_width(amplitude)
    @test decay_width(destructive) ≈ 0.0 atol = 1e-24

    # For P P, the explicit emitted state chooses exactly one
    # elementary-emission assignment (GI Fig. 14); reversing constructor
    # arguments cannot add a second copy of the same pair-creation diagram.
    parent_vector = PhysicalState("rho0-u", 0.90, [(
        basis = BasisState(1, "S", 3, 1; label = "rho0-u", flavors = (:u, :u)),
        coefficient = 1.0,
        wave = s_wave,
    )])
    piplus = pion
    piminus = PhysicalState("pi-", 0.14, [(
        basis = BasisState(1, "S", 1, 0; label = "pi-", flavors = (:d, :u)),
        coefficient = 1.0,
        wave = s_wave,
    )])
    pp = matrix_element(
        TwoMesonChannel(piplus, piminus), operator, parent_vector,
    )
    pp_reversed = matrix_element(
        TwoMesonChannel(piminus, piplus), operator, parent_vector,
    )
    @test decay_width(pp_reversed) ≈ decay_width(pp) rtol=1e-12

end

@testset "General Eq. (19) orbital integrals" begin
    mq = QuarkMassTable("u" => 0.22, "d" => 0.22)
    operator = PseudoscalarEmission(0.73, -0.28, mq)
    qtop = QuarkModelTransitions._QuarkEmission()
    atop = QuarkModelTransitions._AntiquarkEmission()
    direct = QuarkModelTransitions._DirectPseudoscalarPiece()
    recoil = QuarkModelTransitions._RecoilPseudoscalarPiece()
    beta = 0.4
    momentum = 0.31
    alpha = 0.5
    s_wave = OscillatorWave(0, beta, [1.0])
    p_wave = OscillatorWave(1, beta, [1.0])
    d_wave = OscillatorWave(2, beta, [1.0])

    orbital(piece, topology, component, sign, Li, mi, Lf, mf) =
        QuarkModelTransitions._SpectroscopicOrbitalLabel(
            QuarkModelTransitions._Eq19OrbitalLabel(
                piece, topology, component, sign,
            ),
            Li,
            mi,
            Lf,
            mf,
        )
    spatial(label, final_wave, initial_wave, q=momentum) =
        QuarkModelTransitions._eq19_spatial_integral(
            operator, label, final_wave, initial_wave, q, (:u, :d),
        )

    # Independent Cartesian Gaussian result:
    # <P_0|exp(s*i*k*z)|S> = s*i*k/(sqrt(2)*beta) exp[-k^2/(4beta^2)].
    gaussian = exp(-(alpha * momentum)^2 / (4beta^2))
    for (topology, sign) in ((qtop, -1), (atop, 1))
        s_to_p = orbital(direct, topology, 0, sign, 0, 0, 1, 0)
        expected = operator.g * momentum * sign * im * alpha * momentum /
                   (sqrt(2) * beta) * gaussian
        @test spatial(s_to_p, p_wave, s_wave) ≈ expected rtol = 2e-10

        # The axial plane wave preserves orbital m; forbidden projections are
        # exact zeros rather than targeted special cases.
        forbidden = orbital(direct, topology, 0, sign, 0, 0, 1, 1)
        @test spatial(forbidden, p_wave, s_wave) == 0
    end

    # At q=0, the two gradient branches reproduce the analytic oscillator
    # momentum matrix element and Hermitian conjugation between S and P.
    p_to_s = orbital(recoil, qtop, 0, -1, 1, 0, 0, 0)
    s_to_p = orbital(recoil, qtop, 0, -1, 0, 0, 1, 0)
    @test spatial(p_to_s, s_wave, p_wave, 0.0) ≈
          im * operator.h * beta / sqrt(2) atol = 2e-10
    @test spatial(s_to_p, p_wave, s_wave, 0.0) ≈
          -im * operator.h * beta / sqrt(2) atol = 2e-10
    @test spatial(p_to_s, s_wave, p_wave, 0.0) ≈
          conj(spatial(s_to_p, p_wave, s_wave, 0.0)) atol = 2e-10

    # Rotational covariance: all three spherical components of S<->P have the
    # same magnitude when their magnetic projections satisfy m_i=m_f-nu.
    transverse_values = ComplexF64[]
    for component in -1:1
        label = orbital(recoil, qtop, component, -1, 1, -component, 0, 0)
        push!(transverse_values, spatial(label, s_wave, p_wave, 0.0))
    end
    @test all(
        value -> isapprox(
            abs(value), abs(first(transverse_values)); atol = 2e-10,
        ),
        transverse_values,
    )

    # Nothing in the evaluator is specialized to L<=1 or to real momentum.
    generic_d = orbital(recoil, atop, -1, 1, 2, 1, 1, 0)
    mesh_r = collect(0.005:0.005:30.0)
    @test spatial(generic_d, sample_wave(p_wave, mesh_r),
                  sample_wave(d_wave, mesh_r), 0.19 + 0.07im) ≈
          spatial(generic_d, p_wave, d_wave, 0.19 + 0.07im) rtol=2e-5

    # One P-wave parent produces two helicities and correlated S/D partial
    # waves from the same general integral columns; no decay-class formula is
    # selected by the evaluator.
    rho = BasisState(1, "S", 3, 1; label = "rho", flavors = (:u, :u))
    a1 = BasisState(1, "P", 3, 1; label = "A1", flavors = (:u, :u))
    decomposition = QuarkModelTransitions._eq19_angular_decomposition(
        rho,
        a1,
        QuarkModelTransitions._appendix_b_flavor(:pi_zero),
        QuarkModelTransitions._appendix_b_flavor(:pi_plus),
        QuarkModelTransitions._appendix_b_flavor(:pi_plus),
    )
    amplitude = QuarkModelTransitions._eq19_wave_amplitude(
        operator, decomposition, s_wave, p_wave, momentum, (:u, :d),
    )
    @test Set(first(value).relative_L for value in amplitude.partial_waves) == Set((0, 2))
    table_iv_A = (operator.g + operator.h / 4) * beta
    table_iv_S = (
        3operator.h -
        0.5 * (operator.g + operator.h / 4) * momentum^2 / beta^2
    ) * beta
    expected_D_over_S = -table_iv_A * (momentum / beta)^2 /
                        (sqrt(8) * table_iv_S)
    @test last(amplitude.partial_waves[2]) / last(amplitude.partial_waves[1]) ≈
          expected_D_over_S rtol = 2e-12

    for order in 0:6
        x = 0.37 + 0.11im
        value = QuarkModelTransitions._spherical_bessel_j(order, x)
        if order >= 2
            @test value ≈
                  (2order - 1) / x *
                  QuarkModelTransitions._spherical_bessel_j(order - 1, x) -
                  QuarkModelTransitions._spherical_bessel_j(order - 2, x) rtol = 1e-10
        end
    end
end

@testset "Table V high-L single-SHO coefficient" begin
    # In the common-beta single-oscillator limit, the native Eq. (19)
    # calculation must recover the famously small h -> eta eta coefficient.
    # The native partial wave carries an overall external-state phase (+i in
    # this convention); Table V prints a real negative width-amplitude after a
    # different external-state rephasing. Its invariant magnitude is
    # 1/sqrt(241920).
    beta, q = 0.4, 0.31
    masses = QuarkMassTable("u" => 0.22, "d" => 0.22, "s" => 0.419)
    operator = PseudoscalarEmission(1.0, 0.0, masses)
    fwave = OscillatorWave(3, beta, [1.0])
    swave = OscillatorWave(0, beta, [1.0])

    hstate = PhysicalState("h", 2.01, [
        (
            basis = BasisState(1, "F", 3, 4; label = "h-$f", flavors = (f, f)),
            coefficient = inv(sqrt(2.0)),
            wave = fwave,
        ) for f in (:u, :d)
    ])
    eta = PhysicalState("eta", 0.55, [
        (
            basis = BasisState(1, "S", 1, 0; label = "eta-$f", flavors = (f, f)),
            coefficient = c,
            wave = swave,
        ) for (f, c) in ((:u, 0.5), (:d, 0.5), (:s, -inv(sqrt(2.0))))
    ])

    amplitude = QuarkModelTransitions._pseudoscalar_matrix_element(
        TwoMesonChannel(eta, eta), operator, hstate, q,
    )
    H4 = amplitude[PartialWave(4, 0)]
    width_amplitude = sqrt(1000q / (2pi * (2hstate.J + 1))) * H4
    A = (operator.g + operator.h / 4) * beta
    # Table V's single-oscillator overlap q̄^L sqrt(q/2π) exp(-q²/16β²), q in MeV.
    sho_overlap = (q / beta)^4 * sqrt(1000q / (2pi)) * exp(-q^2 / (16beta^2))
    extracted = width_amplitude / (A * sho_overlap)

    @test extracted ≈ im / sqrt(241920) rtol = 2e-12
    @test abs(extracted) ≈ abs(-inv(sqrt(241920))) rtol = 2e-12
end

@testset "Native solved HO/FD S-wave transition agreement" begin
    params, mq = load_parameters_and_quark_masses(
        joinpath(REPOSITORY_ROOT, "data", "parameters.provisional.toml"),
    )
    masses = ConstituentMasses(mq["q"], mq["q"])
    ho = channel_solution(
        params,
        masses,
        0;
        solver = OscillatorSolver(nlevels_per_channel = 2),
        nlevels = 2,
    )
    fd = channel_solution(
        params,
        masses,
        0;
        solver = FiniteDifferenceSolver(
            ngrid = 1200, rmax = 28.0, nlevels_per_channel = 2,
        ),
        nlevels = 2,
    )
    ho_p = channel_solution(
        params,
        masses,
        1;
        solver = OscillatorSolver(nlevels_per_channel = 1),
        nlevels = 1,
    )
    fd_p = channel_solution(
        params,
        masses,
        1;
        solver = FiniteDifferenceSolver(
            ngrid = 1200, rmax = 28.0, nlevels_per_channel = 1,
        ),
        nlevels = 1,
    )
    operator = PseudoscalarEmission(0.7, 0.3, mq)
    topology = QuarkModelTransitions._QuarkEmission()
    labels = (
        QuarkModelTransitions._Eq19OrbitalLabel(
            QuarkModelTransitions._DirectPseudoscalarPiece(), topology, 0, -1,
        ),
        QuarkModelTransitions._Eq19OrbitalLabel(
            QuarkModelTransitions._RecoilPseudoscalarPiece(), topology, 0, -1,
        ),
    )
    value(solution, label, final_level, initial_level) =
        QuarkModelTransitions._eq19_spatial_integral(
            operator,
            QuarkModelTransitions._SpectroscopicOrbitalLabel(label, 0, 0, 0, 0),
            radial_wave(solution, final_level),
            radial_wave(solution, initial_level),
            0.45,
            (:q, :q),
        )

    # The 0.3% gate is measured, not guessed: the companion checkpoint records
    # an FD 450--1800 refinement. The worst HO/FD case is the cancellation-prone
    # 1S--2S direct overlap (0.233%); all non-node-sensitive columns are <0.1%.
    for label in labels, (final_level, initial_level) in
        ((1, 1), (1, 2), (2, 1), (2, 2))
        ho_value = value(ho, label, final_level, initial_level)
        fd_value = value(fd, label, final_level, initial_level)
        @test abs(ho_value - fd_value) / max(abs(ho_value), 1e-12) < 3e-3
    end

    # The first genuinely general-orbital certificate: P->S direct and all
    # three recoil components agree across independent native solvers below
    # 0.1%. Magnetic labels follow m_i=m_f-nu.
    general_labels = (
        QuarkModelTransitions._SpectroscopicOrbitalLabel(
            labels[1], 1, 0, 0, 0,
        ),
        QuarkModelTransitions._SpectroscopicOrbitalLabel(
            labels[2], 1, 0, 0, 0,
        ),
        QuarkModelTransitions._SpectroscopicOrbitalLabel(
            QuarkModelTransitions._Eq19OrbitalLabel(
                QuarkModelTransitions._RecoilPseudoscalarPiece(), topology, 1, -1,
            ),
            1, -1, 0, 0,
        ),
        QuarkModelTransitions._SpectroscopicOrbitalLabel(
            QuarkModelTransitions._Eq19OrbitalLabel(
                QuarkModelTransitions._RecoilPseudoscalarPiece(), topology, -1, -1,
            ),
            1, 1, 0, 0,
        ),
    )
    for label in general_labels
        ho_value = QuarkModelTransitions._eq19_spatial_integral(
            operator,
            label,
            radial_wave(ho, 1),
            radial_wave(ho_p, 1),
            0.45,
            (:q, :q),
        )
        fd_value = QuarkModelTransitions._eq19_spatial_integral(
            operator,
            label,
            radial_wave(fd, 1),
            radial_wave(fd_p, 1),
            0.45,
            (:q, :q),
        )
        @test abs(ho_value - fd_value) / max(abs(ho_value), 1e-12) < 1e-3
    end
end
