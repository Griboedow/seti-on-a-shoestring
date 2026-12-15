"""Display projections and the separate differential-label check."""
import json
import numpy as np
import matplotlib.pyplot as plt
from study import HERE


def draw():
    d=json.loads((HERE/"trials.json").read_bytes())
    fig,ax=plt.subplots(1,2,figsize=(10.4,4.7),sharey=True)
    fig.subplots_adjust(left=.085,right=.97,top=.705,bottom=.22,wspace=.16)
    fig.text(.028,.921,"The reference needs to follow the burst",fontsize=17,weight="bold")
    fig.text(.028,.829,"Later two-step projection   /   Two sectors   /   Percentages show correct simulated label changes on retained pairs",
             color="#3d5164",fontsize=10)
    colors=["#85919d","#196891","#087d65"]
    for a,(name,title) in zip(ax,[("FRB20190617A","20190617A   ·   2.56 µs"),
                                  ("FRB20221022A_4","20221022A   ·   10.24 µs diagnostic")]):
        r=d[name]["orders"]["2"]["simulated"]["full"]
        modes=["frozen","constant","affine"]
        height=[r[k]["two_1"] for k in modes]
        a.bar(range(3),height,width=.62,color=colors)
        a.axhline(.18,color="#ad5a30",ls="--",lw=1,zorder=0)
        a.axhline(0,color="#485058",lw=.8)
        a.set_xticks(range(3),["Frozen","Local mean","Local slope"])
        a.set_title(title,fontsize=11.2,weight="bold",pad=11)
        a.set_ylim(-.86,.94)
        a.set_yticks([-.6,-.3,0,.3,.6,.9])
        a.spines[["top","right","bottom"]].set_visible(False)
        a.tick_params(axis="both",labelsize=9.4,length=0,pad=8)
        for j,k in enumerate(modes):
            y=height[j]
            position=max(y+.06,.25) if y>0 else y-.06
            a.text(j,position,f"{r[k]['correct']:.1%}",
                   color=colors[j],ha="center",va="bottom" if y>0 else "top",weight="bold")
    fig.text(.028,.055,"Dashed line at +0.18. Other checks also apply. The two-step projection is unchanged by a full simulated rotation at the true order.",
             fontsize=9.2,color="#3d5164")
    fig.savefig(HERE/"tracking.png",dpi=180)
    plt.close(fig)


if __name__=="__main__":
    draw()
