"""Show two passing ridge fits and the different histories of inferred choices."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from inject import add, parameters
from acquire import HERE, inputs
from receiver import paired, prepare, valid, design, learn, trains, repetition
from search import raw, locked


def panel(data, group, tile, name):
    p = parameters(group,tile)
    def series(i):
        x = data[i][:,:,tile*16:(tile+1)*16]
        return trains([add(z,[25193,group,tile,i,j],p,name,.12,32)[0]
                       for j,z in enumerate(x)])
    model = learn(prepare(valid(series(0))[:2]))
    scan = series(2)
    x,y = paired(prepare(valid(scan)))
    return model[0],x,y,repetition(scan,model)


if __name__ == "__main__":
    locked()
    rows = inputs.read(HERE/"trials.csv")
    chosen = [{(int(r["group"]),int(r["tile"])) for r in rows if r["model"] == name and
               r["passed"] == "1" and int(r["amplitude"])==32 and float(r["offset"])==.12}
              for name in ("driven","smooth")]
    g,tile = min(chosen[0]&chosen[1])
    seq = inputs.schedule()[g*6:g*6+6]
    lookup = {r["key"]: r["sha256"] for r in inputs.read(HERE/"manifest.csv")}
    data = raw(seq,lookup)
    ink = "#163149"
    fig, axes = plt.subplots(1,2,figsize=(10,5.25))
    fig.subplots_adjust(left=.085,right=.97,bottom=.22,top=.75,wspace=.20)
    for i, (name,title) in enumerate([("driven","Perturbed chaotic update"),("smooth","Sinusoidal pulse heights")]):
        fit,x,y,peak = panel(data,g,tile,name)
        ax = axes[i]
        ax.scatter(x,y,s=10,color="#197688",alpha=.52,lw=0)
        t = np.linspace(0,1,9)
        for j in (-1,1):
            ax.plot(t,np.array(fit["nodes"])+j*fit["offset"],lw=2,color="#b34919")
        ax.set_xlim(-.12,1.12)
        ax.set_ylim(-.12,1.12)
        ax.set_title(title,loc="left",weight="bold",fontsize=12,color=ink,pad=10)
        ax.set_xticks(np.arange(0,1.1,.25))
        ax.set_yticks(np.arange(0,1.1,.25))
        ax.set_xlabel("Current pulse area")
        if not i:
            ax.set_ylabel("Next pulse area")
        ax.set_axisbelow(True)
        ax.spines[["right","top"]].set_visible(False)
        ax.grid(color="#e1e9ed",lw=.6)
        ax.text(0,-.31,f"Peak correlation of inferred choices    {peak:.3f}",
                transform=ax.transAxes,color=ink,weight="bold",fontsize=10)
    fig.text(.055,.923,"Two simulated signals pass the same branch test",weight="bold",color=ink,fontsize=17)
    fig.text(.055,.855,seq[0]["source"]+f" background, tile {tile}. Lines fitted on the first scan. Points from the next target scan.",
             color="#455e73",fontsize=10.4)
    fig.savefig(HERE/"branches.png",dpi=145)
