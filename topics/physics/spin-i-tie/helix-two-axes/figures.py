# DRAFT figure for round 19
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
fig,(L,R)=plt.subplots(1,2,figsize=(13,5.2),gridspec_kw={'width_ratios':[1.2,1]})
P=np.linspace(0.001,np.pi-0.001,1000); cols=['#1565c0','#2e7d32','#ef6c00','#c62828']
for th,c in zip((0.05,0.5,1.0,1.4),cols):
    t=np.tan(th/2); s=2*t*t*np.sin(P)/(1-t*t*np.cos(P)); s/=s.max(); pk=np.degrees(np.arccos(t*t))
    L.plot(np.degrees(P),s,color=c,lw=2.3,label=f'steps of {np.degrees(th):.0f}°: twist peaks at {pk:.0f}°'); L.scatter([pk],[1],color=c,zorder=5)
L.axvline(90,color='#555',ls=':'); L.text(92,0.05,'90°: where the flips\nanticommute',fontsize=9.5,color='#555')
L.set_xlabel('angle between the two axes (degrees)'); L.set_ylabel('twist, scaled to its peak'); L.set_xticks(range(0,181,30)); L.set_ylim(0,1.12)
L.legend(loc='upper right',fontsize=8.8); L.set_title('Small helix steps peak at 90°; big steps peak earlier',fontsize=11)
R.axis('off'); R.set_xlim(0,1); R.set_ylim(0,1)
rows=[('one axis (the helix):','#333'),('  g₁ ∘ g₂ = (g₁ + g₂)/(1 − g₁g₂)','#333'),('  angles add, order doesn\'t matter','#555'),
      ('two axes:','#333'),('  g₁ ∘ g₂ = (g₁ + g₂ + g₁×g₂)/(1 − g₁·g₂)','#c62828'),('  the twist is the cross product g₁×g₂','#c62828'),
      ('  it comes from the spin product,','#555'),('  so the helix inherits the sign','#555')]
for i,(t_,c) in enumerate(rows): R.text(0.02,0.92-i*0.115,t_,fontsize=12 if '∘' in t_ else 10.5,color=c,family='monospace' if '∘' in t_ else None)
R.set_title('The helix law on two axes is the known rule for composing rotations',fontsize=11)
fig.suptitle('DRAFT  round 19: the time helix on two axes twists most at 90° for small steps, but it inherits the sign rather than making it',fontsize=11.5,color='#b71c1c')
fig.tight_layout(); fig.savefig('ht1_twist.png',dpi=130)
