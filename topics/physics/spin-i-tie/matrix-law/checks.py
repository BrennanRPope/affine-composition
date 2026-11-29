# DRAFT. Round 18: the law with spin-matrix values, A o B = A + B + k A B. Does it supply the anticommuting sign?
import json, numpy as np
rng=np.random.default_rng(18); res={}
I=np.eye(2); X=np.array([[0,1],[1,0]],complex); Y=np.array([[0,-1j],[1j,0]]); Z=np.diag([1,-1]).astype(complex)
law=lambda A,B,k: A+B+k*A@B
flip=lambda n: (n[0]*X+n[1]*Y+n[2]*Z)/np.linalg.norm(n)
rnd=lambda: rng.normal(size=(2,2))+1j*rng.normal(size=(2,2))
# R1: the lift still turns the law into multiplication, so the matrix law stays associative, but order now matters
d1=d2=0; d3=1e9
for _ in range(200):
    A,B,C=rnd(),rnd(),rnd(); k=rng.normal()
    d1=max(d1,np.abs(I+k*law(A,B,k)-(I+k*A)@(I+k*B)).max())
    d2=max(d2,np.abs(law(law(A,B,k),C,k)-law(A,law(B,C,k),k)).max())
    d3=min(d3,np.abs(law(A,B,k)-law(B,A,k)).max())
res['R1']=d1<1e-12 and d2<1e-12 and d3>1e-3
# R2: the twist (order difference) is k (AB - BA); for the flips X and Z it is the third axis with an i: -2ik Y
res['R2']=all(np.allclose(law(X,Z,k)-law(Z,X,k),-2j*k*Y) for k in (-2,-1,0.5,1,3))
# R3: averaging the two orders gives A + B + (k/2)(AB + BA). For unit flips at angle phi that extra term is k cos(phi) I,
#     so the order average is plain addition (the k = 0 law) exactly when the flips anticommute (phi = 90 degrees)
phis=np.radians(np.arange(0,181,15)); n0=np.array([0,0,1.]); corr={}
for k in (-2,1):
    corr[k]=[float(np.abs((law(flip(n0),flip(np.array([np.sin(p),0,np.cos(p)])),k)+law(flip(np.array([np.sin(p),0,np.cos(p)])),flip(n0),k))/2
                           -(flip(n0)+flip(np.array([np.sin(p),0,np.cos(p)])))).max()) for p in phis]
res['R3']=all(abs(c-abs(k*np.cos(p)))<1e-12 for k in corr for c,p in zip(corr[k],phis)) and \
          [int(round(np.degrees(p))) for p,c in zip(phis,corr[1]) if c<1e-12]==[90]
# R4: the twist is largest at the same angle: |AB - BA| = 2 sin(phi), top at 90 degrees, zero for commuting flips
tw=[float(np.linalg.norm(flip(n0)@flip(np.array([np.sin(p),0,np.cos(p)]))-flip(np.array([np.sin(p),0,np.cos(p)]))@flip(n0),2)) for p in phis]
res['R4']=np.allclose(tw,2*np.abs(np.sin(phis))) and int(round(np.degrees(phis[int(np.argmax(tw))])))==90
# R5: the law does not force it. Flips at any angle obey the matrix law (lift and associativity) equally well;
#     the anticommuting case is singled out only by asking for the largest twist / a classical order average
ok=True
for p in phis:
    A,B=flip(n0),flip(np.array([np.sin(p),0,np.cos(p)]))
    for k in (-2,1): ok&= np.allclose(I+k*law(A,B,k),(I+k*A)@(I+k*B))
res['R5']=ok
# R6: with plain-number values and one dial the law is commutative; with two dials the affine steps x -> (1+k a)x + a
#     twist by (k1 - k2) a b (round 1, S2). Checked numerically.
f=lambda a,k: (lambda x:(1+k*a)*x+a)
d=[abs(f(a,k1)(f(b,k2)(x))-f(b,k2)(f(a,k1)(x))-(k1-k2)*a*b) for a,b,k1,k2,x in rng.normal(size=(200,5))]
res['R6']=max(d)<1e-12 and all(abs(law(np.array([[a]]),np.array([[b]]),k)-law(np.array([[b]]),np.array([[a]]),k))[0,0]<1e-15 for a,b,k in rng.normal(size=(50,3)))
for kk,v in res.items(): print(kk,"PASS" if v else "FAIL")
print(f"{sum(res.values())}/{len(res)} passed")
json.dump({'passed':{kk:bool(v) for kk,v in res.items()},'angles_deg':[int(round(np.degrees(p))) for p in phis],
           'order_average_extra_k1':corr[1],'twist_size':tw},open('results.json','w'),indent=1)
