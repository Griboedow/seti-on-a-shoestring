"""Plot the measured timing, error and positive-work tradeoff."""
import json
import matplotlib.pyplot as plt
import numpy as np
from engine import HERE


def draw():
    d = json.loads((HERE/"summary.json").read_bytes())
    rows = [d[k][a]["channel"] for k,a in
            [("original","send"),("fast","send"),("slow","send"),("fast","repeat")]]
    labels = ["Original","Fast","Slow","Fast × 8"]
    colors = ["#6e7885","#15688a","#10806d","#b65e29"]
    fig,axes = plt.subplots(1,3,figsize=(11.4,4.35),sharey=True)
    fig.subplots_adjust(left=.117,right=.97,bottom=.215,top=.695,wspace=.31)
    fig.text(.028,.91,"A longer cycle saves power. Repetition buys accuracy.",fontsize=17,weight="bold")
    fig.text(.028,.815,"One weak command per input, except for the eight-vote comparison. All four returns count.",
             fontsize=10.6,color="#435467")
    for a,(title,key,scale,bounds,ticks) in zip(axes,[
        ("Misses per 10,000 inputs","correct",-1e4,(.75,20000),[1,10,100,1000,10000]),
        ("Positive work per input","positive_per_input",1,(10,6000),[10,100,1000]),
        ("Bits per 1,000 periods","bit_rate",1e3,(.8,45),[1,2,5,10,20])]):
        a.set_xscale("log")
        a.set_xlim(*bounds)
        a.set_xticks(ticks,[f"{t:,}" for t in ticks])
        a.set_yticks(range(4),labels)
        a.set_ylim(3.6,-.6)
        a.set_title(title,fontsize=11.4,loc="left",weight="bold",pad=12)
        for j,r in enumerate(rows):
            x = scale*(r[key]-(scale<0))
            a.hlines(j,bounds[0],x,color=colors[j],lw=3)
            a.scatter(x,j,s=56,fc=colors[j],ec="white",lw=.8,zorder=3)
            label = f"{x:,.0f}" if x>=200 else f"{x:.2f}"
            a.annotate(label,(x,j),xytext=(7,0),textcoords="offset points",va="center",fontsize=9.5)
        a.grid(axis="x",c="#d7dee6",lw=.7)
        a.set_axisbelow(True)
        a.spines[:].set_visible(False)
        a.tick_params(which="both",length=0,pad=6,axis="x",labelsize=9)
        a.tick_params(axis="y",length=0,pad=6,labelsize=10)
        a.minorticks_off()
    fig.text(.028,.047,"Log scales. Misses include erasures. Work is in model units without recovery. Rate uses single-symbol mutual information.",
             fontsize=9.5,color="#435467")
    fig.savefig(HERE/"budget.png", dpi=180)
    plt.close(fig)


if __name__=="__main__":
    draw()
