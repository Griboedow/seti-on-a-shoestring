"""Show the withheld astrometry and the independently withheld spectral test for C48."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from orbit import *

def main():
    z=curve(C48)
    s=Search(z)
    p,b,g,ss=s.best(z.y)
    y=residual(s.qv,z.y[s.v])
    pred=residual(s.qv,harmonic(z.t[s.v],z.x[s.v],p)@b)
    scale=(pred@y)/(pred@pred)
    assert abs(p-P48)<1.e-6
    assert abs(scale-.95695343)<1.e-6
    save("c48_validation.csv",[dict(transit_id=i,group=k,tcb_minus_ref=t,predicted_mas=u,
         measured_mas=v) for i,k,t,u,v in zip(z.tid[s.v],z.g[s.v],z.t[s.v],pred,y)])
    d=pd.read_csv(ROOT/"rvs_profile.csv")
    sel=d[d.code=="C48"]
    ink="#182d42"
    teal="#087a76"
    rust="#b74928"
    plt.rcParams.update({"font.size":10.5,"axes.spines.right":False,"axes.spines.top":False,
                         "axes.labelcolor":ink,"text.color":ink,"xtick.color":ink,"ytick.color":ink,
                         "axes.edgecolor":"#b3c2ca","figure.facecolor":"white"})
    fig,ax=plt.subplots(1,2,figsize=(10.5,4.7))
    fig.subplots_adjust(left=.085,right=.974,bottom=.18,top=.75,wspace=.31)
    fig.text(.055,.91,"C48  /  The 130-day prediction",weight="bold",size=17)
    fig.text(.055,.847,"Gaia DR4 2095551965773599360   ·   Each panel uses observations held out from its own fit.",color="#415970")
    for a in ax:
        a.grid(True,color="#e1e8ed",linewidth=.65)
        a.set_axisbelow(True)
    u=ax[0]
    lim=.53
    u.plot([-lim,lim],[-lim,lim],color="#567588",ls="--",lw=1.2)
    u.scatter(pred,y,color=teal,s=33,alpha=.88,edgecolor="white",linewidth=.5)
    u.set(xlim=(-lim,lim),ylim=(-lim,lim),xlabel="Predicted along-scan residual (mas)",
          ylabel="Measured residual (mas)")
    u.set_title("30 astrometric visits",loc="left",weight="bold",pad=10)
    u.text(.04,.92,"Fitted scale  0.957",transform=u.transAxes,color=teal,weight="bold")
    u.text(.96,.04,"Dashed line = exact agreement",ha="right",transform=u.transAxes,size=9)
    u=ax[1]
    u.axhline(0,color="#567588",lw=1.1,ls="--")
    u.axvline(1.,color=rust,alpha=.48,lw=1.1,ls=":")
    u.plot(sel.scale,sel.fixed_score,lw=2.2,color=rust)
    v=sel.loc[np.isclose(sel.scale,1.),"fixed_score"].iloc[0]
    u.scatter([1.],[v],s=45,color=rust,edgecolor="white",zorder=4)
    u.set_title("20 usable spectra",loc="left",weight="bold",pad=10)
    u.set(xlabel="Multiplier of predicted orbital velocity",ylabel="Score gain over static spectrum",xlim=(-3,3))
    u.set_ylim(min(sel.fixed_score)-.8,max(.5,max(sel.fixed_score))+.9)
    u.annotate("Frozen prediction",xy=(1.,v),xycoords="data",xytext=(.71,.19),textcoords="axes fraction",
               ha="center",color=rust,arrowprops=dict(arrowstyle="->",color=rust,lw=1.2))
    fig.savefig(ROOT/"c48.png",dpi=180)
    plt.close(fig)


if __name__=="__main__":
    main()
