"""K5 frame dragging: a 3D spring net (simple cubic, equal springs to the 6 nearest and 12 face-diagonal neighbours,
which makes it elastically isotropic) with a knot core twisted by a small angle phi about z. Edge held.
Returns the net's local rotation omega = curl(u)/2 along the z axis and in the equator."""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spl
def drag(L=30,phi=0.01,core=1):
    g=np.arange(L)-(L-1)/2; X,Y,Z=np.meshgrid(g,g,g,indexing='ij'); P=np.stack([X,Y,Z],-1).reshape(-1,3)
    idx=np.arange(L**3).reshape(L,L,L)
    nb=[(1,0,0),(0,1,0),(0,0,1),(1,1,0),(1,-1,0),(1,0,1),(1,0,-1),(0,1,1),(0,1,-1)]
    rows=[];cols=[];vals=[]
    for d in nb:
        d=np.array(d); n=d/np.linalg.norm(d); nn=np.outer(n,n)
        sl_a=tuple(slice(max(0,-k),L-max(0,k)) for k in d); sl_b=tuple(slice(max(0,k),L-max(0,-k)) for k in d)
        a=idx[sl_a].ravel(); b=idx[sl_b].ravel()
        for p,q,sg in ((a,a,1),(b,b,1),(a,b,-1),(b,a,-1)):
            for r in range(3):
                for c in range(3):
                    if nn[r,c]!=0: rows.append(3*p+r);cols.append(3*q+c);vals.append(np.full(len(p),sg*nn[r,c]))
    K=sp.csr_matrix((np.concatenate(vals),(np.concatenate(rows),np.concatenate(cols))),shape=(3*L**3,3*L**3))
    edge=(np.abs(P)>(L-1)/2-0.5).any(1); cor=(np.abs(P)<=core+1e-9).all(1)
    u=np.zeros((L**3,3)); u[cor,0]=-phi*P[cor,1]; u[cor,1]=phi*P[cor,0]   # small rigid turn of the core about z
    fix=edge|cor; fr=np.where(~fix)[0]; fi=np.ravel([[3*i,3*i+1,3*i+2] for i in fr]); fx=np.where(np.repeat(fix,3))[0]
    uf=u.ravel(); rhs=-K[fi][:,fx]@uf[fx]
    sol,info=spl.cg(K[fi][:,fi],rhs,rtol=1e-11,maxiter=6000); uf[fi]=sol; U=uf.reshape(L,L,L,3)
    gx=np.gradient(U,axis=0); gy=np.gradient(U,axis=1); gz=np.gradient(U,axis=2)
    wz=0.5*(gx[...,1]-gy[...,0]); c=(L-1)//2 if L%2 else None
    m=L//2  # L even: centre between nodes; use L odd
    return g,wz,U
if __name__=='__main__':
    g,wz,U=drag(L=31)
    m=15
    for k in range(2,12): print(k, wz[m,m,m+k], wz[m+k,m,m], wz[m+k,m,m]/wz[m,m,m+k])
