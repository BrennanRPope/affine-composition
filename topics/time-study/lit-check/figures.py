# DRAFT figure for the time-study lit check (Nov 28 2026)
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
C={"known":"#2e9e5b","close":"#e8a33a","new":"#c2378f"}
rows=[("Shared time axis, rate swings in a four-leaf","known","helix picture of it","Manasse-Misner 1963; arXiv 2309.05599"),
("c cuts curvature 20 to 6; balanced leaves the four-leaf","known","'balanced' = neighbour chain at rest","Pirani 1957; Baez-Bunn 2005"),
("Twist B = i E from Bianchi plus c","close","identity read as the chain closing up","EM Faraday step; Przanowski et al. 2023"),
("One chain, one i: wave and quantum phase","close","both in one chain","Kolkowitz et al. 2016"),
("Arrow and speed limit at one point, -1/k","new","the join (pieces known)","Wilson 2006; Bondi k-calculus; Landauer"),
("The law a+b+kab as time's step","new","using the law as time","Biro 2008 (law family, no time)")]
fig,ax=plt.subplots(figsize=(11,4.6)); ax.set_xlim(0,10); ax.set_ylim(-0.6,len(rows)-0.4); ax.invert_yaxis(); ax.axis("off")
lab={"known":"KNOWN","close":"CLOSE","new":"APPEARS NEW"}
for i,(c,v,y,s) in enumerate(rows):
    ax.text(0,i,c,va="center",fontsize=10.5)
    ax.add_patch(plt.Rectangle((4.55,i-0.3),1.35,0.6,color=C[v])); ax.text(5.225,i,lab[v],ha="center",va="center",color="white",fontweight="bold",fontsize=9)
    ax.text(6.1,i-0.13,"yours: "+y,va="center",fontsize=9.5,color="#c2378f")
    ax.text(6.1,i+0.17,s,va="center",fontsize=8.5,color="#555")
ax.set_title("DRAFT · Time study vs published work (lit check, Nov 28 2026)\ngreen = in print, orange = close known work, magenta = nothing found after a short search",fontsize=11)
plt.tight_layout(); plt.savefig("lc1_verdicts.png",dpi=150)
