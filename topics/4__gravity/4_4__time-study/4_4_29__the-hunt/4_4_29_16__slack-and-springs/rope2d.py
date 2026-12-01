"""The 4.4.29.13 rope in 2D, self-contained: two coils (stiff lambda1 = 8, loose lambda2), one shared link turn.
single_tail(lam2) relaxes one (1,1) tangle and returns the loose coil's width deficit 1 - |psi2| along an axis."""
import numpy as np
N,h=81,0.5; c=(N-1)/2; I,J=np.mgrid[0:N,0:N]; Xs,Ys=(I-c)*h,(J-c)*h
def potg(psi,lams):
    L=np.array(lams)[:,None,None]; return h*h*L/2*(abs(psi)**2-1)*psi
def relax(psi,Ax,Ay,lams,steps,lr=0.1,lrA=0.1):
    for t in range(steps):
        Ux,Uy=np.exp(-1j*h*Ax)[None],np.exp(-1j*h*Ay)[None]; g=np.zeros_like(psi)
        g[:,:-1,:]+=psi[:,1:,:]*Ux[:,:-1,:]-psi[:,:-1,:]; g[:,1:,:]+=psi[:,:-1,:]*np.conj(Ux[:,:-1,:])-psi[:,1:,:]
        g[:,:,:-1]+=psi[:,:,1:]*Uy[:,:,:-1]-psi[:,:,:-1]; g[:,:,1:]+=psi[:,:,:-1]*np.conj(Uy[:,:,:-1])-psi[:,:,1:]
        g-=potg(psi,lams)
        gAx,gAy=np.zeros_like(Ax),np.zeros_like(Ay)
        gAx[:-1,:]=-h*np.imag(np.conj(psi[:,:-1,:])*psi[:,1:,:]*Ux[:,:-1,:]).sum(0)
        gAy[:,:-1]=-h*np.imag(np.conj(psi[:,:,:-1])*psi[:,:,1:]*Uy[:,:,:-1]).sum(0)
        B=(Ax[:-1,:-1]+Ay[1:,:-1]-Ax[:-1,1:]-Ay[:-1,:-1])/h
        gAx[:-1,:-1]+=h*B; gAx[:-1,1:]-=h*B; gAy[1:,:-1]+=h*B; gAy[:-1,:-1]-=h*B
        Ax[1:-1,1:-1]-=lrA*gAx[1:-1,1:-1]; Ay[1:-1,1:-1]-=lrA*gAy[1:-1,1:-1]
        psi[:,1:-1,1:-1]+=lr*g[:,1:-1,1:-1]
    return psi,Ax,Ay
def single_tail(lam2,steps=6000):
    r=np.hypot(Xs,Ys); th=np.arctan2(Ys,Xs)
    psi=np.stack([np.tanh(r)*np.exp(1j*th)]*2).astype(complex)
    xm,ym=Xs+h/2,Ys; r2=xm**2+ym**2+1e-12; Ax=-ym/r2*(1-np.exp(-r2))
    xm,ym=Xs,Ys+h/2; r2=xm**2+ym**2+1e-12; Ay=xm/r2*(1-np.exp(-r2))
    psi,Ax,Ay=relax(psi,Ax,Ay,(8.0,lam2),steps)
    j=int(c); xs=Xs[int(c):,j]; dw=1-abs(psi[1,int(c):,j])
    return xs,dw
