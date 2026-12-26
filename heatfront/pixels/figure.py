"""Show the parts of the measured images that carry no first moments."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle
import numpy as np
import pandas as pd

from verify import remove

INK,BLUE,RED,GOLD,GREEN="#162c43","#2e61a2","#ba422b","#ce7c18","#007b6b"
palette=LinearSegmentedColormap.from_list("contrast",[BLUE,"#f8fafc",RED])
plt.rcParams.update({"font.family":"DejaVu Sans","text.color":INK,"font.size":10.2,
                     "axes.titleweight":"bold","axes.titlecolor":INK})
scores=pd.read_csv("scores.csv").query('window==60 and zone=="shape"').set_index(["sector","wave"])
frames=pd.read_csv("shapes.csv").query("inside")
n=frames.sector.nunique()
height=1.16*n+2.55
fig=plt.figure(figsize=(10.6,height))
fig.text(.045,1-.38/height,"LHS 1817   /   What the flare image predicts beyond a position shift",size=15.8,weight="bold")
fig.text(.046,1-.68/height,"Each pair shows the combined data. Percentages give the error reduction with separate sets of observing days.")
for start,title in [(.15,"In phase with brightness"),(.575,"A quarter cycle later")]:
    fig.text(start,1-1.11/height,title,size=12.4,weight="bold")
    for x,label in zip((.052,.196,.333),("Prediction","Observed","Reduction")):
        fig.text(start+x,1-1.42/height,label,ha="center",size=9.7)
fig.text(.08,1-1.42/height,"Sector",ha="center",size=9.7)
for row,(sector,g) in enumerate(frames.groupby("sector")):
    y=1-(2.10+1.16*row)/height
    fig.text(.08,y,str(sector),ha="center",va="center",weight="bold",size=13.6)
    fig.add_artist(plt.Line2D([.045,.965],[y+.56/height]*2,color="#d8e1e9",linewidth=.7))
    for j,key in enumerate(("P","H")):
        start=(.15,.575)[j]
        values=remove(g[[key+"_pred","P_diff" if j==0 else "H"]].to_numpy(),g)
        scale=np.max(abs(values))
        for k,x in enumerate((.052,.196)):
            ax=fig.add_axes([start+x-.061,y-.485/height,.122,.97/height])
            ax.set_aspect("equal")
            ax.set_axis_off()
            ax.set_xlim(g.x.min()-.55,g.x.max()+.55)
            ax.set_ylim(g.y.min()-.55,g.y.max()+.55)
            for i,rec in enumerate(g.itertuples()):
                col=palette(.5+.5*values[i,k]/scale)
                ax.add_patch(Rectangle((rec.x-.49,rec.y-.49),.98,.98,fc=col,ec="#dde6ed",lw=.4))
        gain=scores.loc[(sector,key),"gain"]
        fig.text(start+.333,y,f"{gain:+.0%}",ha="center",va="center",weight="bold",size=13,
                 color=GREEN if gain>0 else RED)
last=y-.55/height
fig.add_artist(plt.Line2D([.045,.965],[last]*2,color="#d8e1e9",linewidth=.8))
fig.text(.046,.45/height,"Red and blue show positive and negative changes. Each pair uses a common scale. Blank pixels lie outside the aperture.",size=9.3)
fig.text(.046,.19/height,"The positions and total light used to make the predictions are projected out of every image.",size=9.3)
fig.savefig("shape.png",dpi=154)
