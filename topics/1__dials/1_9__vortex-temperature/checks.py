"""Vortex temperature, the three mappings and the Bell mechanism: light checks (about 15 seconds). Each check fails by assert.
Run through the repo's runner: python3 tools/run_checks.py topics/1__dials/1_9__vortex-temperature/checks.py
The sampling is seeded, so the order numbers below are reproduced exactly; the thresholds are loose on purpose."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import vortex_temperature as vt
import mappings as mp
import bell

S, Z = vt.sample()                                   # 13 temperatures x 300 samples, about 3 s
D, SAME, E = vt.order_measures(S, Z)
SAME = SAME.mean(0); K = -vt.BETAN                   # dial k*N = -beta*N
ROWS, ACROSS = vt.nonadditivity(S, Z, np.random.default_rng(1))

def test_energy_matches_a_direct_pair_sum():
    rng = np.random.default_rng(5); z = 0.8*np.sqrt(rng.random(8))*np.exp(2j*np.pi*rng.random(8)); s = np.array([1., -1.]*4)
    e = sum(s[i]*s[j]*vt.pair_G(z[i], z[j]) for i in range(8) for j in range(i + 1, 8)) + 0.5*sum(vt.self_g(z))
    assert np.isclose(vt.energy(z, s), e)

def test_lift_as_boltzmann_weight_makes_the_law_add_energies():
    assert vt.lift_identity_check(np.random.default_rng(2)) < 1e-12

def test_crowd_phase_and_stream_function_are_harmonic_partners():
    assert vt.harmonic_partner_check(S, Z[-1, list(vt.BETAN).index(0)]) < 1e-6

def test_middle_of_the_dial_is_random():
    assert abs(SAME[K == 0][0] - 9/19) < 0.05      # pure chance for 10 + and 10 -

def test_order_rises_along_the_dial():
    assert np.all(np.diff(SAME[::-1]) > -0.02)       # same-spin share grows from k*N = -120 to +120

def test_negative_temperature_clumps_positive_temperature_pairs():
    assert SAME[K >= 60].min() > 0.95 and SAME[K <= -90].max() < 0.35

def test_clumped_energy_composes_by_a_scale_not_by_the_law():
    assert ACROSS["err_scale"] < 0.02 and ACROSS["err_law"] > 3*ACROSS["err_scale"]

# ---- mapping 1: the lift is the superfluid wave, a core is a wall point
def test_wall_is_the_absorbing_element():
    assert mp.wall_is_absorbing() < 1e-12

def test_two_vortices_composed_by_the_law_move_like_the_point_vortex_crowd():
    r = mp.gp_dipole_speed(8.0)                      # Gross-Pitaevskii run, about 4 s
    assert abs(r["speed"]/r["point_vortex"] - 1) < 0.05

# ---- mapping 2: one k from pairs predicts "at least one of n"
def test_one_k_predicts_at_least_one_of_n_random_and_clumped():
    out = {}
    for bn in (0, -120):
        P0 = mp.none_of_n(Z[:, list(vt.BETAN).index(bn)], S); out[bn] = mp.fit_k_and_predict(P0)
    assert abs(out[0][1] + 1) < 0.05 and out[0][4] < 0.03            # random crowd: k = -1, independent chances
    assert abs(out[-120][1] + 2) < 0.05 and out[-120][4] < 0.03      # clumped: k = -2, the element sits at the wall

# ---- mapping 3: the deterministic motion is the gradient flow of the same energy
def test_kirchhoff_velocity_matches_the_energy():
    rng = np.random.default_rng(3); z = 0.7*np.sqrt(rng.random(6))*np.exp(2j*np.pi*rng.random(6)); s = np.array([1., -1.]*3)
    v = mp.velocity(z, s); h = 1e-6
    for i in range(6):
        dx = np.zeros(6, complex); dx[i] = h; dy = 1j*dx
        g = (vt.energy(z + dx, s) - vt.energy(z - dx, s))/(2*h) + 1j*(vt.energy(z + dy, s) - vt.energy(z - dy, s))/(2*h)
        assert abs(v[i] - (-1j*g/s[i])) < 1e-5*max(1, abs(v[i]))

# ---- Bell at the heart
def test_shared_rotation_composed_by_the_law_gives_minus_cosine():
    d = np.linspace(-np.pi, np.pi, 101); lam = np.random.default_rng(8).uniform(0, 2*np.pi, d.size)
    assert np.max(np.abs(bell.correlation_from_mechanism(0.0, d, lam) + np.cos(d))) < 1e-12

def test_tsirelson_reached_and_local_mechanisms_stop_at_2():
    assert abs(bell.chsh(lambda a, b: bell.correlation_from_mechanism(a, b, 0.0)) - 2*np.sqrt(2)) < 1e-12
    assert abs(bell.chsh_sampled(n=200_000) - 2*np.sqrt(2)) < 0.03
    assert bell.chsh_sampled(n=200_000, local=True) < 2.03

def test_no_signal_bob_rate_ignores_alice_setting():
    rates = [np.mean(bell.sample_outcomes(a, bell.B, 200_000)[1] > 0) for a in (0.0, 1.9)]
    assert max(abs(r - 0.5) for r in rates) < 0.005

if __name__ == "__main__":
    tests = [(n, f) for n, f in list(globals().items()) if n.startswith("test_")]
    for n, f in tests:
        f(); print(f"PASS {n[5:].replace('_', ' ')}")
    print(f"{len(tests)}/{len(tests)} checks pass")
