# DRAFT summary figure for rounds 13 to 17
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
fig,ax=plt.subplots(figsize=(14,7.2)); ax.axis('off'); ax.set_xlim(0,14); ax.set_ylim(0,7.7)
def box(x,y,w,h,title,body,col,rnd):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0.05',fc='white',ec=col,lw=2.5))
    ax.text(x+w/2,y+h-0.28,title,ha='center',va='top',fontsize=11,weight='bold',color=col)
    ax.text(x+w/2,y+h/2-0.18,body,ha='center',va='center',fontsize=9.5)
    if rnd: ax.text(x+w-0.08,y+0.1,rnd,ha='right',va='bottom',fontsize=8,color='#777')
def arrow(a,b,lab=None,col='#333'):
    ax.annotate('',b,a,arrowprops=dict(arrowstyle='->',lw=2,color=col))
    if lab: ax.text((a[0]+b[0])/2,(a[1]+b[1])/2+0.12,lab,ha='center',fontsize=9,color=col,bbox=dict(fc='white',ec='none',pad=1))
box(5.5,5.9,3,1.05,'The law','a ∘ b = a + b + k·a·b',"#333",None)
box(0.2,3.6,3.2,1.5,'k = 0: entropy','the coin rule leaves only\nShannon; proof compiled\nin CI','#1565c0','rounds 8, 15')
box(3.9,3.6,3.2,1.5,'k = +1: counting','local tomography is the law\non the numbers a state needs\n(a restatement)','#2e7d32','round 13')
box(7.6,3.6,3.0,1.5,'k = −2: flips (XOR)','complex steps make a smooth\nqubit turn about one axis;\nonly k = −2 stays reversible','#6a1b9a','round 14')
box(11.0,3.6,2.8,1.5,'Not in the law','finiteness, equivalent\nsubspaces, all\nmeasurements','#9e9e9e','round 13')
box(6.2,1.0,3.6,1.6,'Two flips, one sign rule','if XZ = −ZX: full 3D spin,\nand the third axis needs i\n(commuting flips give none)','#c62828','round 16')
box(10.4,1.0,3.4,1.6,'Where the sign comes from','maximal uncertainty (50/50)\nis the sign; real numbers allow\n2 such flips, a 3rd needs i','#ef6c00','round 17')
for x in (1.8,5.5,9.1,12.4): arrow((7,5.85),(x,5.15))
arrow((9.1,3.55),(8.4,2.65),'+ anticommuting sign','#c62828')
arrow((10.35,1.8),(9.85,1.8),None,'#ef6c00')
ax.text(0.2,1.75,'Bottom line\n• The law shows up with three different dials,\n   so it reads as a shared grammar, not one dial.\n• Spin and i meet at one spot: two flips that\n   are as incompatible as possible.\n• The law doesn\'t force that sign, but with\n   matrix values the sign is where its order\n   matters most (round 18).',fontsize=10,va='center')
ax.text(0.2,7.45,'DRAFT  summary of rounds 13 to 17: where spin and i meet',fontsize=13,color='#b71c1c')
fig.savefig('sum1_map.png',dpi=130,bbox_inches='tight')
