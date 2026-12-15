"""A-only display and an untuned phase comparison. The stored panel is only for display."""
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
from scipy.fft import rfft2
from archive import FILES,ROOT,read
from receiver import Window

teal="#00766c"
rust="#ac4623"
navy="#173346"
gray="#627989"


def display():
    w=Window(FILES[0],"A")
    p=abs(rfft2(w.p,s=(2*w.n,2*w.m)))**2
    f=np.fft.fftshift(np.fft.fftfreq(2*w.n,w.dt))*1000
    d=np.arange(p.shape[1])*w.du/2
    p=np.fft.fftshift(p,axes=0)
    use=(abs(f)<27)
    keep=(d<=218)
    z=p[use][:,keep]
    return dict(x=f[use],y=d[keep],db=(10*np.log10(np.maximum(z.T,1.e-30)/np.median(z))).astype("f4"))


def draw():
    if "--raw" in sys.argv:
        np.savez_compressed(ROOT/"power_map.npz",**display())
    with np.load(ROOT/"power_map.npz") as data:
        x,y,z=data["x"],data["y"],data["db"]
    bank=read("forecasts.csv")
    fits=read("fringes.csv")
    eta=float(read("ridge.csv")[0]["eta"])
    plt.rcParams.update({"font.size":9.5,"axes.spines.right":False,"axes.spines.top":False,
                         "axes.spines.left":False,"axes.spines.bottom":False,"axes.titleweight":"bold",
                         "text.color":navy,"xtick.color":"#405265","ytick.color":"#405265"})
    fig,(a,b)=plt.subplots(1,2,figsize=(11.65,4.85),gridspec_kw={"width_ratios":[1.05,1]})
    fig.subplots_adjust(left=.075,right=.965,top=.75,bottom=.24,wspace=.27)
    fig.text(.028,.91,"Arecibo pulsars   /   Predicting a fringe from the start of a scan",fontsize=15.8,weight="bold")
    fig.text(.028,.843,"B0834+06 shows an arc of scattered power. One of six predicted fringes cleared the first check. None cleared both.",fontsize=10)
    dx,dy=(x[1]-x[0])/2,(y[1]-y[0])/2
    a.imshow(z,extent=(x[0]-dx,x[-1]+dx,y[0]-dy,y[-1]+dy),aspect="auto",origin="lower",
             cmap="magma",vmin=-3,vmax=27,interpolation="bilinear")
    a.plot(x,eta*x*x,color="#b2f6ec",alpha=.85,lw=1,ls="--")
    a.set(xlim=(x[0],x[-1]),ylim=(0,217),xlabel="Differential Doppler (mHz)",ylabel="Delay (µs)")
    for r in bank[:3]:
        a.scatter(float(r["rate_mhz"]),float(r["delay_us"]),facecolors="none",edgecolor="white",s=92,lw=1.5)
    a.set_title("B0834+06   ·   selection interval A",loc="left",pad=10)
    b.axvspan(-45,45,ymin=2/3,ymax=1,facecolor="#d8efe8")
    b.plot([-45,-45,45,45],[3,2,2,3],color=teal,lw=1,ls=":")
    b.text(0,2.85,"Pass region",color=teal,fontsize=8,ha="center")
    for j in range(6):
        rows=fits[3*j+1:3*j+3]
        xc=[float(v["error_deg"]) for v in rows]
        yc=[float(v["amplitude_ratio"]) for v in rows]
        color=teal if j<3 else rust
        if abs(xc[1]-xc[0])<180:
            b.plot(xc,yc,lw=1.3,color=color,alpha=.55)
        b.scatter(xc[:1],yc[:1],c=color,s=42,marker="o",zorder=3)
        b.scatter(xc[1:],yc[1:],edgecolor=color,facecolor="white",s=43,lw=1.7,marker="s",zorder=3)
        if j==2:
            b.annotate("119 µs",xy=(xc[0],yc[0]),xytext=(-88,2.70),color=navy,
                       arrowprops=dict(arrowstyle="-",color=gray,lw=.9),fontsize=8.5)
    b.grid(axis="y",lw=.5,color="#cbd3df")
    b.set(xlim=(-187,187),ylim=(0,3),xticks=[-180,-90,-45,0,45,90,180],
          xlabel="Phase error relative to A (degrees)",ylabel="Amplitude / nearby rms")
    b.set_title("Same delay and Doppler   ·   later intervals",loc="left",pad=10)
    leg=[Line2D([],[],color=teal,lw=2,label="B0834+06"),Line2D([],[],color=rust,lw=2,label="B1937+21"),
         Line2D([],[],color=navy,ls="",marker="o",label="B"),
         Line2D([],[],color=navy,ls="",mfc="white",marker="s",label="C")]
    b.legend(handles=leg,ncol=4,frameon=False,fontsize=8.5,loc="upper center",bbox_to_anchor=(.51,-.22))
    fig.text(.075,.085,"White circles mark the three forecasts. The dashed curve is the fit to A.",fontsize=8.4)
    fig.text(.075,.035,"Left panel shows log power. Right panel also requires twice the amplitude at opposite Doppler. Connecting lines pair the two checks.",fontsize=8.4,color=gray)
    fig.savefig(ROOT/"scintillation.png",dpi=150)


if __name__=="__main__":
    draw()
