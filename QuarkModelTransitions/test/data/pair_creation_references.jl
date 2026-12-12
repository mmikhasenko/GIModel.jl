# Closed-form SHO 3P0 amplitudes for equal beta and equal quark masses:
#   M_LS = gamma / (pi^(1/4) beta^(1/2)) P_LS(x) exp(-x^2/12),  x = P/beta.
# P_LS counts both diagrams with unit flavor weight.
# ABS  = Ackleh, Barnes, Swanson, PRD 54, 6811 (1996), hep-ph/9604355, Eqs. (8)-(15).
# BCPS = Barnes, Close, Page, Swanson, PRD 55, 4157 (1997), hep-ph/9609339, App. A.

const _fP1S = x -> -(2^5 / 3^3) * x                                # BCPS (A4)
const _fP2S = x -> -(2^4.5 * 5 / 3^4.5) * x * (1 - 2x^2 / 15)     # BCPS (A11)

const PAIR_CREATION_CLOSED_FORMS = Dict{Symbol,Function}(
    :S3_to_S1S1_10 => x -> -(2^5 / 3^3) * x,                        # ABS (8)
    :P3J2_to_S1S1_20 => x -> 2^6 / (3^4 * sqrt(5)) * x^2,           # ABS (9)
    :P3J2_to_S3S1_21 => x -> -2^5.5 / (3^3.5 * sqrt(5)) * x^2,      # ABS (10)
    :P3J1_to_S3S1_01 => x -> 2^5 / 3^2.5 * (1 - 2x^2 / 9),          # ABS (11)
    :P3J1_to_S3S1_21 => x -> -2^5.5 / 3^4.5 * x^2,                  # ABS (12)
    :P3J0_to_S1S1_00 => x -> 2^4.5 / 3^2 * (1 - 2x^2 / 9),          # ABS (13)
    :P1_to_S3S1_01 => x -> -2^4.5 / 3^2.5 * (1 - 2x^2 / 9),         # ABS (14)
    :P1_to_S3S1_21 => x -> -2^6 / 3^4.5 * x^2,                      # ABS (15)
    :S3_to_S3S1_11 => x -> -sqrt(2) * _fP1S(x),                     # BCPS (A6)
    :S3_to_S3S3_01 => x -> sqrt(1 / 3) * _fP1S(x),                  # BCPS (A7) 1P1
    :S3_to_S3S3_21 => x -> -sqrt(20 / 3) * _fP1S(x),                # BCPS (A7) 5P1
    :S1_to_S3S1_11 => x -> -sqrt(3) * _fP1S(x),                     # BCPS (A9)
    :S1_to_S3S3_11 => x -> sqrt(6) * _fP1S(x),                      # BCPS (A10)
    :S3_2S_to_S1S1_10 => _fP2S,                                     # BCPS (A11)
)

closed_form_amplitude(key, gamma, beta, P) =
    gamma / (pi^0.25 * sqrt(beta)) * PAIR_CREATION_CLOSED_FORMS[key](P / beta) *
    exp(-(P / beta)^2 / 12)

# rho+ -> pi+ pi0 at gamma = 0.4 on GI waves from FiniteDifferenceSolver(ngrid = 240,
# rmax = 24.0) with the default parameters and GI masses (M_rho = 0.7711 GeV).
# The standalone research engine on the same momentum waves gives 19.82735687456927 MeV.
const PAIR_CREATION_GI_RHO_WIDTH_MEV = 19.827356874569
