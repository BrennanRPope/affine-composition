# DRAFT. Round 19: the time helix chain run on two axes. Does its twist peak where the flips anticommute?
# The helix (bridges-study/helix-from-operation) is a self-composition on the two-dial law a o b = (a + b + k ab)/(1 - d ab)
# at k = 0, d = +1: tangent addition. Here the values become spin matrices: a step of angle th about axis n is
# the "tangent" g = tan(th/2) n, and the step itself is U(g) = (I - i g.sigma)/sqrt(1 + |g|^2) = exp(-i th n.sigma/2).
import json, numpy as np
from scipy.linalg import expm
rng=np.random.default_rng(19); res={}
X=np.array([[0,1],[1,0]],complex); Y=np.array([[0,-1j],[1j,0]]); Z=np.diag([1,-1]).astype(complex); S=[X,Y,Z]; I=np.eye(2)
dot=lambda g: sum(gi*s for gi,s in zip(g,S))
U=lambda g: (I-1j*dot(g))/np.sqrt(1+g@g)
def g_of(V):   # read the tangent back off a step: V = c (I - i g.sigma) up to sign
    c=np.trace(V)/2; return np.real(np.array([1j*np.trace(V@s)/2 for s in S])/c)
two_dial=lambda a,b,k,d: (a+b+k*a*b)/(1-d*a*b)
# H1: on plain numbers the helix law (k = 0, d = +1) adds angles: tan a o tan b = tan(a + b)
res['H1']=max(abs(two_dial(np.tan(a),np.tan(b),0,1)-np.tan(a+b)) for a,b in rng.uniform(-.7,.7,(300,2)))<1e-12
# H2: on two axes it becomes g1 o g2 = (g1 + g2 + g1 x g2)/(1 - g1.g2), exactly composing the two steps
#     (the Rodrigues-Gibbs rule for composing rotations, Rodrigues 1840)
gl=lambda g1,g2: (g1+g2+np.cross(g1,g2))/(1-g1@g2)
d=[]
for _ in range(300):
    g1,g2=rng.normal(size=(2,3))*0.6
    if abs(1-g1@g2)<1e-2: continue
    d.append(np.abs(g_of(U(g1)@U(g2))-gl(g1,g2)).max())
res['H2']=max(d)<1e-10
# H3: on one shared axis the cross term vanishes and H2 is the plain helix law again
res['H3']=all(np.allclose(gl(np.tan(a)*n,np.tan(b)*n),np.tan(a+b)*n) for a,b in rng.uniform(-.7,.7,(50,2)) for n in [np.array([0,0,1.])])
# H4: the twist (order difference) is 2 (g1 x g2)/(1 - g1.g2): the cross product, carried by the spin product
tw=lambda g1,g2: gl(g1,g2)-gl(g2,g1)
res['H4']=all(np.allclose(tw(g1,g2),2*np.cross(g1,g2)/(1-g1@g2)) for g1,g2 in rng.normal(size=(100,2,3))*0.5)
# H5: where is the twist largest? For two steps of the same size t = tan(th/2), |twist| = 2 t^2 sin(phi)/(1 - t^2 cos(phi)),
#     largest at cos(phi) = t^2: exactly 90 degrees only as the steps shrink; finite steps peak at a smaller angle
phis=np.linspace(1e-3,np.pi-1e-3,20001); peaks={}
for th in (0.05,0.5,1.0,1.4):   # steps below 90 degrees (t < 1), where the twist stays finite
    t=np.tan(th/2); size=[np.linalg.norm(tw(t*np.array([0,0,1.]),t*np.array([np.sin(p),0,np.cos(p)]))) for p in phis[::50]]
    pk=np.degrees(phis[::50][int(np.argmax(size))]); peaks[th]=float(pk)
res['H5']=all(abs(peaks[th]-np.degrees(np.arccos(np.tan(th/2)**2)))<0.6 for th in peaks) and abs(peaks[0.05]-90)<0.6 and peaks[1.4]<50
# H6: the helix chain inherits the sign, it doesn't make it: put the same two-dial law on two axes whose flips commute
#     (two separate bits) and the twist is zero for every pair of steps
A=np.kron(X,I); B=np.kron(I,X); E=np.eye(4)
Uc=lambda a,b: expm(-1j*(a*A+b*B)/2)
res['H6']=max(np.abs(expm(-1j*a*A/2)@expm(-1j*b*B/2)-expm(-1j*b*B/2)@expm(-1j*a*A/2)).max() for a,b in rng.uniform(-3,3,(50,2)))<1e-12
for kk,v in res.items(): print(kk,"PASS" if v else "FAIL")
print(f"{sum(res.values())}/{len(res)} passed")
print("H5 twist peak angle (degrees) by step angle th:",{f'{k:.2f}':round(v,1) for k,v in peaks.items()})
json.dump({'passed':{kk:bool(v) for kk,v in res.items()},'peak_angle_deg':{str(k):v for k,v in peaks.items()}},open('results.json','w'),indent=1)
