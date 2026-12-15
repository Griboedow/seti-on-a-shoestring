"""Exact order example and failure mechanisms on the same seven-bit alphabet."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from ordering import HERE,CODES,BITS


def main():
    navy, blue, red, grey = "#142F48","#006C85","#BF5026","#607381"
    plt.rcParams.update({"font.size":10.5,"axes.spines.right":False,"axes.spines.top":False,
                         "axes.edgecolor":"#bac9d0","axes.labelcolor":navy,
                         "text.color":navy,"xtick.color":grey,"ytick.color":grey})
    fig,ax = plt.subplots(2,2,figsize=(11.1,6.45),layout="constrained",
                          gridspec_kw={"hspace":.12,"wspace":.06})
    rev = pd.read_csv(HERE/"reversals.csv")
    dist = pd.read_csv(HERE/"distances.csv")
    word = 77
    for j,(k,label,color) in enumerate([("map","Tent map",blue),("digital","Digital order",red)]):
        a = ax[0,j]
        y = CODES[k][word]+1
        a.vlines(np.arange(7),0,y[:7],lw=3,color=color,alpha=.72)
        a.scatter(np.arange(7),y[:7],s=45,color=color)
        a.axhline(y[-1],lw=.95,color=navy,ls="--")
        a.scatter([7],[y[-1]],s=70,color=navy,marker="D")
        a.set_xticks(np.arange(8),labels=list(map(str,BITS[word].astype(int)))+["pivot"])
        a.set_ylim(0,8.65)
        a.set_yticks(range(1,9))
        a.set_title(label+" for the same seven bits",weight="bold",loc="left")
        a.set(xlabel="Bit read by comparing each pulse with the last",ylabel="Brightness rank")
        vals = dist[(dist.code==k)&(dist.distance<=4)]
        bar = ax[1,0].bar(vals.distance+.185*(2*j-1),vals.nearest_words,width=.355,
                          color=color,label=label)
        ax[1,0].bar_label(bar,padding=2,fontsize=9)
        v = rev[rev.code==k]
        ax[1,1].plot(v.lower_rank,100*v.nearest_word,"o-",color=color,label=label)
    ax[1,0].set_xticks([1,2,3,4])
    ax[1,0].set(ylim=(0,86),xlabel="Pair reversals to the closest other word",ylabel="Number of words")
    ax[1,0].legend(frameon=False,loc="upper right",fontsize=9)
    ax[1,0].set_title("How close are the 128 possible messages?",weight="bold",loc="left")
    ax[1,1].set_xticks(np.arange(1,8),labels=[f"{i}–{i+1}" for i in range(1,8)])
    ax[1,1].set(ylim=(56,103),xlabel="Two brightness ranks exchanged",ylabel="Exact recovery (%)")
    ax[1,1].legend(frameon=False,loc="lower center",ncol=2,fontsize=9)
    ax[1,1].set_title("One swap matters most near the middle",weight="bold",loc="left")
    fig.savefig(HERE/"order.png",dpi=165)


if __name__=="__main__":
    main()
