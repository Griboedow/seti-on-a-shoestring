"""Control the coarse-channel DC spike and test the teeth selected in the first recording."""
from comb import *
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

def main():
    q=pairs().set_index("key",drop=False)
    totals=pd.read_csv(ROOT/"comb.csv")
    teeth=pd.read_csv(ROOT/"teeth.csv")
    training=teeth[(teeth.key=="p48")&(teeth.power>=8)].order.to_numpy()
    print("Selected orders",training)
    fig,axes=plt.subplots(2,1,figsize=(10,6.6),height_ratios=[1,1.3])
    ax=axes[0]
    colors={"S":"#006B73","R":"#B44922"}
    notes=[]
    for row in totals.itertuples():
        r=q.loc[row.key]
        z=subset(r,row.first,row.stop)
        native_channel=np.argmax(z,axis=1)+row.first
        assert np.all(native_channel%(2**20)==2**19)
        freq=ticks(r,native_channel[0],native_channel[0]+1)[0]
        with np.load(SCR/f"teeth_{row.key}.npz") as data:
            stack=data["stack"]
            shifts=data["shifts"]
            order=data["orders"]
            offsets=data["offsets"]
        assert order[np.unravel_index(stack.argmax(),stack.shape)[0]]==60
        response=maximum_filter1d(stack,size=15,axis=1)[:,80:-80]
        clean=response[order!=60].mean(axis=0)
        fixed=response[np.isin(order,training)].mean(axis=0)
        mid=len(shifts)//2
        notes.append(dict(key=r.key,dc_channel=native_channel[0],dc_MHz=freq*1e-6,
                   without_dc=clean[mid],rank_without_dc=int((clean>=clean[mid]).sum()),
                   shift_without_dc=shifts[clean.argmax()],different_scan=(r.key!="p48"),
                   at_selected_teeth=fixed[mid],median=np.median(fixed),rank=int((fixed>=fixed[mid]).sum()),
                   shift_hz=shifts[fixed.argmax()],translations=len(fixed)))
        if row.key in ("p48","p53"):
            d=teeth[teeth.key==r.key]
            marker="o" if row.key=="p48" else "^"
            label="Initial star pointing" if row.key=="p48" else "Final reference pointing"
            ax.scatter(d.order,d.power,marker=marker,s=26,c=colors[r.target[-1]],alpha=.77,label=label)
        use=np.abs(offsets)<=155
        profile=stack[np.isin(order,training)][:,use].mean(axis=0)
        scale=max(np.max(profile),1.)
        y=5-(int(r.key[1:])-48)
        axes[1].plot(offsets[use],y+.80*profile/scale,color=colors[r.target[-1]],lw=1.5)
        axes[1].text(160,y+.27,f"{r.key}   "+("Star" if r.target.endswith("S") else "Reference"),
                     va="center",color=colors[r.target[-1]],fontsize=10)
    table=pd.DataFrame(notes)
    table.to_csv(ROOT/"comb_controls.csv",index=False,lineterminator="\n")
    print(table.round(3).to_string(index=False))
    ax.set(xlabel="Order on the predicted frequency grid",ylabel="Peak response",xlim=(-74,74),ylim=(-.5,31))
    ax.axvspan(-4.5,10.5,color="#E2E9EC",zorder=-1)
    ax.text(3,29,"Fit region",ha="center",va="top",fontsize=9)
    ax.legend(loc="upper right",frameon=False,fontsize=9)
    ax.set_title("A   •   Unseen frequencies follow the predicted spacing",loc="left",weight="bold",fontsize=12)
    ax=axes[1]
    ax.axvline(0,color="#7D8895",linestyle="--",lw=1,zorder=-1)
    ax.set(xlabel="Offset from predicted line position (Hz)",yticks=[],xlim=(-160,230),ylim=(-.4,6))
    ax.set_title("B   •   Combining 17 lines reveals a peak in every reference scan",loc="left",weight="bold",fontsize=12)
    for ax in axes:
        ax.spines[["top","right"]].set_visible(False)
        ax.tick_params(colors="#45535E")
    fig.subplots_adjust(hspace=.50,top=.93,left=.09,right=.96,bottom=.15)
    fig.text(.09,.035,"Parkes  •  MJD 57950  •  Final four integrations of each scan. Each profile in B is scaled to its own peak.",
             fontsize=9,color="#45535E")
    fig.savefig(ROOT/"comb.png",dpi=160)
if __name__=="__main__":main()
