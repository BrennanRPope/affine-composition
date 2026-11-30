"""Fluid lens: light unit tests (well under a second). Each check fails by assert.
Run through the repo's runner: python3 tools/run_checks.py topics/5__fields/5_3_2__fluid-lens/checks.py"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import fluid_lens as fl

def test_into_out_of_round_trip():
    a = np.array([-0.5, 0.0, 0.3, 2.0])
    for k in (1.0, -0.4, 0.0):
        assert np.allclose(fl.out_of(fl.into(a, k), k), a)

def test_compose_matches_the_law():
    a, b, k = 0.3, -0.2, 1.7
    assert np.isclose(fl.compose(np.array([a, b]), k), a + b + k*a*b)

def test_wall_is_refused():
    try: fl.into(np.array([-1.0]), 1.0); assert False
    except ValueError: pass

def test_field_round_trip_and_swirl_check():
    lens = fl.FieldLens(viscosity=0.1); n = 32
    X, Y = np.meshgrid(np.arange(n)*2*np.pi/n, np.arange(n)*2*np.pi/n)
    u = (np.cos(X)*np.cos(Y), -np.sin(X)*np.sin(Y))          # grad of sin(x)cos(y)
    bx, by = lens.out_of(lens.into(u)); assert np.allclose(bx, u[0]) and np.allclose(by, u[1])
    swirl = (u[0] + np.sin(Y), u[1])                          # adds a shear layer
    assert lens.swirl_share(swirl) > 0.1
    try: lens.into(swirl); assert False
    except ValueError: pass

def test_vortex_crowd_circulation_is_2pi_per_vortex():
    x = y = np.linspace(-3, 3, 121); X, Y = np.meshgrid(x, y); om = 2*np.exp(-(X**2 + Y**2))
    z, s = fl.into_vortices(om, x, y, scale=1/50)
    assert len(z) == 50
    for r in (0.5, 1.0, 2.0):
        assert np.isclose(fl.circulation(z, s, 0, r, scale=1/50), fl.QUANTUM*np.sum(np.abs(z) < r)/50)

def test_vortex_crowd_far_field():
    x = y = np.linspace(-3, 3, 121); X, Y = np.meshgrid(x, y); om = 2*np.exp(-(X**2 + Y**2))
    z, s = fl.into_vortices(om, x, y, scale=1/100)
    w = fl.crowd_velocity(z, s, np.array([5.0 + 0j]), 0.3, 1/100)   # far away it looks like one vortex of 2pi
    assert abs(w[0] - 1j/5.0) < 0.02

def test_churning_dial():
    k = fl.churn(4096, 0.1, strength=0.2, rng=np.random.default_rng(0))
    assert np.isclose(fl.effective_dial(k, 0.0), k.mean())
    ke = fl.effective_dial(k, 0.2); assert np.isclose(ke/(1 + ke*0.2), np.mean(k/(1 + k*0.2)))
    assert fl.effective_dial(k, 2.0) is None and fl.local_walls(k, 2.0) > 0

if __name__ == "__main__":
    tests = [(n, f) for n, f in list(globals().items()) if n.startswith("test_")]
    for n, f in tests:
        f(); print(f"PASS {n[5:].replace('_', ' ')}")
    print(f"{len(tests)}/{len(tests)} checks pass")
