"""DRAFT. Shared model for the sharpen round: Kerr line ladder vs the GR main tone.
Units G = c = 1; masses in solar masses, converted with M_sun = 4.925491e-6 s.
"""
import numpy as np

MSUN_S = 4.925491e-6
COUNTS = [2, 3, 4, 6]

# GW150914 baselines (published):
#   ringdown-only, Isi et al. 2019 (PRL 123, 111102): detector-frame M = 68 +- 7, spin 0.63 +- 0.16 (68%),
#   post-peak network SNR ~ 14.
#   full-signal remnant spin, LIGO-Virgo 2016: 0.67 (+0.05 -0.07); we use sigma 0.06.
#   full-signal mass error taken as 6.5% (62 +- 4 source frame), applied to the detector-frame 68.
RING_M, RING_SM, RING_CHI, RING_SCHI, RING_SNR = 68.0, 7.0, 0.63, 0.16, 14.0
IMR_M, IMR_SM, IMR_CHI, IMR_SCHI = 68.0, 68.0 * 0.065, 0.67, 0.06
TOL = 0.125  # 2-sigma half-width of a quarter line spacing: needed to tell "on a line" from "between lines"


def hats(chi):
    """Dimensionless M*T_H, M*Omega_H, M*omega_220 (Berti, Cardoso, Will 2006 fit) for spin chi."""
    s = np.sqrt(1 - chi**2)
    rp = 1 + s
    T = s / (4 * np.pi * rp)
    Om = chi / (2 * rp)
    w = 1.5251 - 1.1568 * (1 - chi) ** 0.1292
    return T, Om, w


def N_gr(chi, D):
    """Where GR's l=m=2 tone sits on the m=2 ladder, in line spacings above 2*Omega_H. Spin only."""
    T, Om, w = hats(chi)
    return (w - 2 * Om) / (T * np.log(D))


def N_measured(f_hz, M_sun, chi, D):
    T, Om, _ = hats(chi)
    return (2 * np.pi * f_hz * M_sun * MSUN_S - 2 * Om) / (T * np.log(D))


def sigma_N(X, D, n=200000, seed=1):
    """Spread of N when every error is X times smaller than for GW150914 (illustrative 1/SNR scaling)."""
    rng = np.random.default_rng(seed)
    M = rng.normal(RING_M, RING_SM, n)
    c = np.clip(rng.normal(RING_CHI, RING_SCHI, n), 0, 0.99)
    f_ring = hats(c)[2] / (M * MSUN_S) / (2 * np.pi)
    sf = f_ring.std()
    f0 = hats(IMR_CHI)[2] / (IMR_M * MSUN_S) / (2 * np.pi)
    Mi = rng.normal(IMR_M, IMR_SM / X, n)
    ci = np.clip(rng.normal(IMR_CHI, IMR_SCHI / X, n), 0, 0.999)
    fi = rng.normal(f0, sf / X, n)
    return N_measured(fi, Mi, ci, D).std(), sf


def X_needed(D):
    s1, _ = sigma_N(1.0, D)
    return s1 / TOL  # sigma_N scales as 1/X
