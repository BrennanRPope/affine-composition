"""Test 3: does a turbulent background make the law's calculations simpler?

Setting: a quantity carried along a ray through a random (turbulent) flow composes step by step
with the law, A = a_1 o_k a_2 o_k ... o_k a_N  (e.g. a redshift or Doppler factor, k = 1).
The background is an Ornstein-Uhlenbeck velocity gradient with correlation time tau_c,
so neighbouring steps are correlated (as in real turbulence, unlike white noise).
Question: what is the average <A>?
  raw route : expand A = sum over nonempty subsets S of k^(|S|-1) prod_{i in S} a_i
              -> 2^N - 1 terms, each needing a joint moment of the background (closure problem).
  naive     : compose the averages, abar o abar o ... (drops the 'Reynolds stress' k*Cov terms).
  law route : in the law's own coordinate phi = ln(1 + k a)/k the composition is a plain sum,
              Phi = sum phi_i, with NO cross terms whatever the correlations; then
              <1 + k A> = exp(k <Phi> + k^2 Var(Phi)/2) (exact for Gaussian phi, 2nd cumulant otherwise),
              Var(Phi) = one double sum over the background's correlation function.
"""
import numpy as np, json
rng = np.random.default_rng(29)
k, dt, mu, sigma, tau_c = 1.0, 0.01, 0.2, 1.0, 0.3
rho = np.exp(-dt/tau_c); s = sigma*dt
Nmax, M = 400, 40000
Ns = np.arange(10, Nmax+1, 10)

def background(M, N):
    g = np.empty((M, N)); g[:, 0] = rng.standard_normal(M)
    for i in range(1, N): g[:, i] = rho*g[:, i-1] + np.sqrt(1-rho**2)*rng.standard_normal(M)
    return s*g                                     # per-step fluctuation, stationary var s^2

def var_phi(N):                                     # closed form double sum for OU correlations
    return s**2*(N*(1+rho)/(1-rho) - 2*rho*(1-rho**N)/(1-rho)**2)

res = {}
for case in ["gaussian_in_law_coordinate", "gaussian_in_raw_coordinate"]:
    g = background(M, Nmax)
    if case == "gaussian_in_law_coordinate":
        phi = mu*dt + g;            a = (np.exp(k*phi) - 1)/k
    else:
        a = mu*dt + g;              phi = np.log1p(k*a)/k
    # composition by the law itself, step by step (the brute-force truth)
    A = np.zeros(M); mc = []
    for i in range(Nmax):
        A = A + a[:, i] + k*A*a[:, i]
        if (i+1) in Ns: mc.append(A.mean())
    mc = np.array(mc)
    abar = a.mean()
    naive = ((1 + k*abar)**Ns - 1)/k
    mphi = phi.mean()
    law = (np.exp(k*mphi*Ns + k**2*var_phi(Ns)/2) - 1)/k
    # renormalized element: the turbulence folded into one number, then the bare law on top
    a_eff = (np.exp(k*mphi + k**2*s**2*(1+rho)/(1-rho)/2) - 1)/k
    renorm = ((1 + k*a_eff)**Ns - 1)/k
    # 'Reynolds stress' of the law for two neighbouring steps: <a o b> - abar o bbar = k Cov(a, b)
    ab = a[:, 0] + a[:, 1] + k*a[:, 0]*a[:, 1]
    rs = ab.mean() - (a[:, 0].mean() + a[:, 1].mean() + k*a[:, 0].mean()*a[:, 1].mean())
    cov = np.cov(a[:, 0], a[:, 1], bias=True)[0, 1]
    se = (np.log1p(k*A)).std()/np.sqrt(M)        # rough scale for MC error
    res[case] = dict(N=Ns.tolist(), monte_carlo=mc.tolist(), naive=naive.tolist(), law_closed_form=law.tolist(),
                     renormalized=renorm.tolist(), a_bar=float(abar), a_eff=float(a_eff),
                     reynolds_stress_measured=float(rs), k_times_cov=float(k*cov),
                     relerr_law_at_Nmax=float(abs(law[-1]-mc[-1])/abs(mc[-1])),
                     relerr_naive_at_Nmax=float(abs(naive[-1]-mc[-1])/abs(mc[-1])),
                     relerr_renorm_at_Nmax=float(abs(renorm[-1]-mc[-1])/abs(mc[-1])),
                     var_phi_closed=float(var_phi(Nmax)), var_phi_measured=float(phi.sum(1).var()))
    r = res[case]
    print(case)
    for kk in ["a_bar", "a_eff", "reynolds_stress_measured", "k_times_cov", "var_phi_closed", "var_phi_measured",
               "relerr_law_at_Nmax", "relerr_renorm_at_Nmax", "relerr_naive_at_Nmax"]:
        print(f"  {kk:26s} {r[kk]:.6g}")
    print(f"  <A> at N={Nmax}: MC {mc[-1]:.4f}  law {law[-1]:.4f}  renorm {renorm[-1]:.4f}  naive {naive[-1]:.4f}")
    assert abs(r['reynolds_stress_measured'] - r['k_times_cov']) < 1e-9
    assert abs(r['var_phi_closed'] - r['var_phi_measured'])/r['var_phi_closed'] < 0.03
    assert r['relerr_law_at_Nmax'] < 0.05 and r['relerr_naive_at_Nmax'] > 0.5
res["term_count_raw"] = {int(n): f"2^{n}-1" for n in [10, 100, 400]}
print("raw expansion terms at N=400: 2^400 - 1 ~ 2.6e120; law route: one closed form")
print("ALL CHECKS PASS")
json.dump(res, open(__file__.replace('check_turbulence.py', 'turbulence_results.json'), 'w'), indent=1)
