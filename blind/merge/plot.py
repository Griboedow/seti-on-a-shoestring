"""Show measured scans and the fitted fundamental on the published Gaia clock."""
from archive import np,read,ROOT
from matplotlib import pyplot as plt
from matplotlib.ticker import MultipleLocator
from matplotlib.lines import Line2D


def plot():
    t=read("predictions.csv.gz")
    i=t.loc[(t.k==1)&t.survives,"source_id"].item()
    assert i==2280112959656306944
    p=read("optical.csv.gz").set_index("source_id").loc[i]
    fig,axes=plt.subplots(2,1,figsize=(8.6,5.25),sharex=True,sharey=True)
    fig.subplots_adjust(left=.105,right=.98,top=.76,bottom=.14,hspace=.10)
    navy,gray="#133052","#72869b"
    fig.text(.105,.92,"V441 Cep   /   The fitted peaks fall inside the eclipse mask",
             color=navy,fontsize=14,weight="bold")
    fig.text(.105,.866,"2010 WISE visits, 190 days apart     •     Gaia period 1.64904 days     •     AllWISE 997n",
             color=navy,fontsize=11)
    key=[Line2D([],[],marker="o",mfc=mc,mec=navy,ls="",label=label)
         for mc,label in [(navy,"Used outside eclipses"),("white","Masked scans")]]
    key.append(Line2D([],[],color=navy,ls="--",label="Outside fit, fundamental only"))
    fig.legend(handles=key,ncol=3,loc="upper left",bbox_to_anchor=(.094,.848),
               fontsize=10,frameon=False,labelcolor=navy,columnspacing=1.8)
    for ax,stage,k,color in zip(axes,["train","test"],[3,2],["#137a75","#b64a19"]):
        s=read(stage+"_scans.csv.gz")
        d=s[(s.source_id==i)&(s.visit==0)]
        a=t[(t.source_id==i)&(t.k==1)&(t.subset=="outside")].iloc[0]
        level,amp,peak=[a[name+"_"+str(k)] for name in ("level","amplitude","peak")]
        for eclipse in ["p","s"]:
            middle=p[eclipse+"_phase"]
            edge=(p[eclipse+"_duration"]/2+np.hypot(p[eclipse+"_phase_error"],
                (d.bjd.mean()-p.reference_time)*p.frequency_error))
            ax.axvspan(middle-edge,middle+edge,color="#e7ecf2",zorder=0)
        x=np.linspace(0,1,500)
        ax.plot(x,100*amp*np.cos(2*np.pi*(x-peak)),ls="--",lw=1.55,color=color)
        for mask,g in d.groupby("outside"):
            ax.errorbar(g.phase,100*(g.f/level-1),yerr=100*g.error/level,fmt="o",color=color,
                        mec=color,mfc=color if mask else "white",ms=5,elinewidth=1.1,zorder=3)
        ax.text(.02,.85,f"W{k}    {amp*100:.2f}%",color=color,fontsize=11,
                transform=ax.transAxes,weight="bold")
        ax.set(xlim=(0,1),ylim=(-31,20),yticks=[-30,-20,-10,0,10])
        ax.grid(axis="y",lw=.6,color=gray,alpha=.27)
        ax.tick_params(axis="both",colors=navy,length=0,pad=5)
        ax.spines[:].set_visible(False)
    axes[-1].xaxis.set_major_locator(MultipleLocator(.1))
    axes[-1].set_xlabel("Orbital phase from Gaia",color=navy,labelpad=8)
    fig.text(.026,.45,"Flux relative to fitted level (%)",ha="center",va="center",
             rotation=90,color=navy,fontsize=10)
    fig.savefig(ROOT/"phase.png",dpi=170)
    plt.close(fig)


if __name__=="__main__":
    plot()
