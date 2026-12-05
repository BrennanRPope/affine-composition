# DRAFT figure for round 18
import json, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
r=json.load(open('results.json')); a=np.array(r['angles_deg']); P=np.linspace(0,180,361)
fig,(L,R)=plt.subplots(1,2,figsize=(13,5.2),gridspec_kw={'width_ratios':[1.2,1]})
L.plot(P,2*np.abs(np.sin(np.radians(P))),color='#c62828',lw=2.5,label='twist: how much order matters, |AB − BA|')
L.plot(P,np.abs(np.cos(np.radians(P))),color='#1565c0',lw=2.5,label='leftover after averaging both orders (k = 1)')
L.scatter(a,r['twist_size'],color='#c62828',s=18,zorder=5); L.scatter(a,r['order_average_extra_k1'],color='#1565c0',s=18,zorder=5)
L.axvline(90,color='#2e7d32',alpha=.35,lw=8); L.text(118,0.95,'90°: the flips anticommute.\nOrder matters most, and\nthe average of both orders\nis plain addition (k = 0)',fontsize=9.5,color='#2e7d32',bbox=dict(fc='white',ec='#2e7d32',alpha=.95),zorder=10)
L.set_xlabel('angle between the two flips (degrees)'); L.set_xticks(range(0,181,30)); L.set_ylim(-.05,2.45)
L.legend(loc='upper left',fontsize=9); L.set_title('The matrix law at work on two flips',fontsize=11)
R.axis('off'); R.set_xlim(0,1); R.set_ylim(0,1)
lines=[('X ∘ Z  =  X + Z + k·XZ','#333'),('Z ∘ X  =  Z + X + k·ZX','#333'),('difference  =  k·(XZ − ZX)  =  −2i k·Y','#c62828'),
       ('the twist is the third axis, with an i','#c62828'),('average  =  X + Z + (k/2)(XZ + ZX)','#1565c0'),('= X + Z  exactly when XZ = −ZX','#1565c0')]
for i,(t,c) in enumerate(lines): R.text(0.02,0.9-i*0.15,t,fontsize=12.5 if i%2==0 or i==1 else 11,color=c,family='monospace' if i in (0,1,2,4) else None)
R.set_title('Order in the law, written out',fontsize=11)
fig.suptitle("DRAFT  round 18: the anticommuting sign is where the law's order matters most and averages out to k = 0",fontsize=12,color='#b71c1c')
fig.tight_layout(); fig.savefig('ml1_order.png',dpi=130)
