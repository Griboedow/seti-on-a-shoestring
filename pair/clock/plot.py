"""Show the top of the orbital and seasonal peaks at equal horizontal scale."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from dense import main
from compare import HERE, data


if __name__ == '__main__':
    dense, old = main()
    _, late, f = data()
    fig,axes = plt.subplots(1,2,figsize=(10,4.1),sharey=True)
    fig.subplots_adjust(left=.095,right=.98,bottom=.20,top=.75,wspace=.10)
    fig.text(.095,.91,'The orbital clock and its closest seasonal rival',size=17,weight='bold',color='#173344')
    for ax, shift, label in zip(axes, [0,-2*late.time.max()/365.25], ['Orbit','Orbit minus two cycles per year']):
        x = dense.cycles-shift
        piece = dense[x.abs()<=.26].sort_values('cycles')
        for col, color in [('raw','#b14b20'),('corrected','#067067')]:
            ax.plot(piece.cycles-shift, 100*piece[col], lw=2.3,color=color,label=col.capitalize())
            ax.axhline(100*old[col].iat[0],color=color,lw=1,ls=':')
        ax.axvline(0,color='#173344',lw=1,ls='--')
        ax.set_title(label,loc='left',size=12,color='#173344')
        ax.set_xlim(-.25,.25)
        ax.spines[['top','right']].set_visible(False)
        ax.grid(axis='y',alpha=.15)
    axes[0].set_ylabel('Weakest group mean (%)')
    axes[1].legend(loc='lower left',frameon=False)
    fig.text(.54,.047,'Additional cycles across the 5,099-day span from each reference',ha='center')
    fig.savefig(HERE/'aliases.png',dpi=150)
