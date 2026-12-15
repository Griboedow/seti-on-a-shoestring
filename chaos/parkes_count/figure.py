"""Plot the measured pulse clock, amplitude alignment and simulated longitude sensitivity."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from power import HERE


def table(name):
    return pd.read_csv(HERE/(name+".csv"))


def main():
    navy, blue, red, grey = "#142F48","#006C85","#BF5026","#607381"
    plt.rcParams.update({"font.size":10.5,"axes.spines.right":False,"axes.spines.top":False,
                         "axes.edgecolor":"#bac9d0","axes.labelcolor":navy,
                         "text.color":navy,"xtick.color":grey,"ytick.color":grey})
    fig,ax = plt.subplots(2,2,figsize=(11.4,6.65),layout="constrained",
                          gridspec_kw={"hspace":.12,"wspace":.075})
    a,b,c,d = ax.ravel()
    t = table("template")
    a.plot(t.bin*.064,t.profile,color=blue,lw=1.3)
    a.axvspan(-48*.064,48*.064,color=blue,alpha=.12,zorder=-2)
    a.set(xlabel="Time relative to the fitted peak (ms)",ylabel="Mean excess (code units)")
    a.set_title("First 800 Parkes rotations",loc="left",weight="bold")
    p = table("offset")
    b.plot(p.start,p.rho,color=blue,lw=1.)
    row = p.loc[p.chosen].iloc[0]
    b.scatter([row.start],[row.rho],c=red,zorder=3)
    b.set(xlabel="Start of 3,900-pulse sequence (raw gate index)",ylabel="Rank correlation")
    b.set_title("Calibration against the published order",loc="left",weight="bold")
    l = table("lags")
    for j,k in enumerate(["B","C"]):
        s = l[(l.section==k)&(l.source=="fast")]
        c.plot(s.lag,s.rho,marker=["o","D"][j],ms=4,color=[blue,red][j],label="Section "+k)
    c.legend(frameon=False,loc="upper right",fontsize=9.5)
    c.set_title("Later Parkes gates versus FAST amplitudes",loc="left",weight="bold")
    c.set(xlabel="Extra offset (rotations)",ylabel="Rank correlation")
    rates = table("phase_rates")
    for k,color,name in [("map",blue,"Tent map"),("digital",red,"Digital order")]:
        s = rates[rates.model==k]
        d.plot(s.step*64,s.word_accuracy*100,"o-",c=color,label=name)
        d.plot(s.step*64,s.bit_accuracy*100,"s--",c=color,alpha=.9)
    d.set_title("Reading artificial shifts within rotations",loc="left",weight="bold")
    d.set(xlabel="Time between neighboring ranks (µs)",ylabel="Correct (%)",ylim=(-2,107))
    d.set_xticks([256,512,1024])
    d.plot([],[],"s--",c=grey,label="Individual bits")
    d.plot([],[],"o-",c=grey,label="Full words")
    d.legend(frameon=False,loc="upper left",ncol=2,fontsize=9.3)
    fig.savefig(HERE/"rotation.png",dpi=165)


if __name__=="__main__":
    main()
