"""Display native polarization angles on the same support used in the test."""
import matplotlib.pyplot as plt
import numpy as np
from reduction import HERE, N, data, exposure


def draw():
    fig,ax = plt.subplots(2,3,figsize=(12,5.55),sharex=True,
                          gridspec_kw={"height_ratios":[.85,1.2]})
    fig.subplots_adjust(left=.085,right=.976,top=.755,bottom=.21,wspace=.22,hspace=.095)
    t = (np.arange(N)+.5-N/2)*.00256
    fig.text(.028,.924,"Bright polarization can still lose its phase reference",weight="bold",size=17)
    fig.text(.028,.853,"CHIME/FRB   •   2.56 µs per sample   •   Dashed lines mark the frozen time split",
             size=10.4,color="#3d5164")
    for j,(name,x,off,cut) in enumerate(data()):
        wt,sig=exposure.weights(x,off)
        a,b = ax[:,j]
        strength=(abs(x)/sig).min(axis=0)
        a.plot(t,strength,lw=.6,c="#1c617e")
        a.axhline(5,c="#af5940",lw=.85)
        keep = wt>0
        # Rotate only for display. The zero point is a common angle for both bands.
        center=(x*wt).sum()
        for v,c in zip(x,["#116993","#cb6334"]):
            b.scatter(t[keep], np.degrees(np.angle(v[keep]*center.conjugate()))*.5,
                      s=2,color=c,alpha=.64,linewidths=0)
        for panel in (a,b):
            panel.axvline((cut-N/2)*.00256,c="#4e5161",ls="--",lw=1)
            panel.spines[["top","right"]].set_visible(False)
            panel.tick_params(labelsize=8.5)
            panel.set_xlim(t.min(),t.max())
        a.set_ylim(bottom=0)
        b.set_ylim(-51,51)
        b.set_yticks([-40,-20,0,20,40])
        b.axhline(0,color="#b8c2c8",lw=.65,zorder=0)
        a.set_title(name[3:]+"  ·  "+["development","reduced band","validation"][j],
                    color="#1e3a51",weight="bold",size=10.5)
    ax[0,0].set_ylabel("Weaker-set S/N",fontsize=10)
    ax[1,0].set_ylabel("Relative angle (°)",fontsize=10)
    ax[1,1].set_xlabel("Time from intensity peak (ms)",fontsize=10)
    fig.text(.028,.043,"Position angles use the two frequency sets (blue and orange) where both pass the brightness cut. Angles are centered for display only.",
             color="#3d5164",fontsize=9.6)
    fig.savefig(HERE/"profiles.png",dpi=180)
    plt.close(fig)


if __name__=="__main__":
    draw()
