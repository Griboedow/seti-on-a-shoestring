"""Show the paired scans and the gain learned from other stars."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from model import ROOT,PRIOR,FRAMES,PEAK,np,pd,design

points=pd.read_csv(ROOT/"points.csv").query('mode=="filled" and radius==3.5')
archive=pd.read_csv(PRIOR.parent/"phase/wise.csv").query("source=='LHS1817' and band==2")
ink,accent,grey,third="#162e46","#006d72","#647587","#ad5517"
plt.rcParams.update({"text.color":ink,"axes.edgecolor":"#b3c2cc","axes.labelcolor":ink,
    "xtick.color":ink,"ytick.color":ink,"font.size":11})
fig,axes=plt.subplots(1,2,figsize=(11,4.9),sharey=True)
for ax,(run,g),name in zip(axes,points.groupby("run"),["March","September"]):
    z=g.merge(FRAMES,left_on="index",right_index=True).merge(
        archive[["scan_id","frame_num","relative"]],on=["scan_id","frame_num"])
    mat,_=design(z,run)
    h=z.groupby("scan_id")[["phase","relative","surface","surface_gain"]].mean()
    order=h.sort_values("phase")
    ax.axhline(0,color="#b8c5cc",lw=1)
    for k,c,marker,label in [("relative",grey,"o","Catalog"),("surface",accent,"o","Direct sums"),
            ("surface_gain",third,"+","Detector prediction")]:
        b=mat[0]@z[k].to_numpy()
        y=(order[k]/b[0]-1)*100
        ax.scatter(order.phase,y,marker=marker,s=52,facecolors="none" if k=="relative" else c,
                   edgecolors=c if k=="relative" else None,color=c,linewidths=1.5,label=label,zorder=3)
        if k=="surface":
            p=np.linspace(0,1,200)
            u=2*np.pi*(p-PEAK[run])
            ax.plot(p,100*(b[1]*np.cos(u)+b[2]*np.sin(u))/b[0],color=c,lw=2,label="Fit to sums")
    ax.set_title(f"{name} 2010  ·  {len(h)} scans",loc="left",weight="bold",fontsize=12)
    ax.set(xlabel="Orbital phase",xlim=(-.035,1.035),ylim=(-9.5,9.5),yticks=[-8,-4,0,4,8])
    ax.spines[["top","right"]].set_visible(False)
    ax.grid(axis="y",color="#e8edf0",lw=.8)
axes[0].set_ylabel("Change from fitted level (%)")
fig.text(.072,.915,"LHS 1817 at 4.6 µm on the same WISE scans",fontsize=17,weight="bold")
fig.subplots_adjust(left=.085,right=.98,bottom=.24,top=.785,wspace=.10)
fig.legend(*axes[0].get_legend_handles_labels(),loc="lower center",frameon=False,ncol=4)
fig.savefig(ROOT/"scans.png",dpi=150)
