"""Plot biological replicates from per-animal aggregate tables."""
from pathlib import Path
import sys
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import pandas as pd

root=Path(sys.argv[1])
def table(name):
    return pd.read_csv(root/(name+".tsv"),sep="\t")
lineages=table("mouse_lineages")
depth=table("depth_standardized_lineages")
expr=table("held_out_expression")
qc=table("mouse_qc").set_index("animal")
animals=["A1","A4","A2","A3"]
palette={"deletion":"#a9403b","control":"#226477"}
symbols={"deletion":"s","control":"o"}
fig,axes=plt.subplots(1,3,figsize=(11.1,4.4))
for ax,(gene,title) in zip(axes[1:],[("Nr0b1","B    Nr0b1"),("Sox9","C    Sox9")]):
    for i,a in enumerate(animals):
        g=qc.loc[a,"group"]
        v=expr[(expr.animal==a)&(expr.lineage=="Sertoli")&(expr.gene==gene)]
        if len(v):
            ax.scatter(i,v.mean_cp10k.iloc[0],s=66,c=palette[g],marker=symbols[g])
    ax.set(title=title,ylabel="Mean expression in assigned Sertoli cells\n(CP10k per cell)",xticks=range(4),xticklabels=animals,xlim=(-.55,3.55))
    ax.set_ylim(bottom=0)
ax=axes[0]
for i,a in enumerate(animals):
    g=qc.loc[a,"group"]
    raw=lineages[(lineages.animal==a)&(lineages.call=="Sertoli")].fraction.iloc[0]*100
    adj=depth[(depth.animal==a)&(depth.lineage=="Sertoli")].depth_standardized_fraction.iloc[0]*100
    ax.plot([i-.10,i+.10],[raw,adj],color=palette[g],linewidth=1.2)
    ax.scatter(i-.10,raw,s=60,c=palette[g],marker=symbols[g],zorder=2)
    ax.scatter(i+.10,adj,s=60,facecolors="white",edgecolors=palette[g],marker=symbols[g],zorder=3)
ax.set(title="A    Sertoli assignment",ylabel="Cells assigned Sertoli (%)",xticks=range(4),xticklabels=animals,xlim=(-.55,3.55))
ax.set_ylim(bottom=0)
for ax in axes:
    ax.set_title(ax.get_title(),loc="left",fontsize=12,fontweight="bold",pad=12)
    ax.set_title("",loc="center");ax.grid(axis="y",alpha=.18);ax.set_axisbelow(True);ax.spines[["top","right"]].set_visible(False)
    ax.set_xlabel("Mouse")
fig.subplots_adjust(left=.08,right=.985,top=.84,bottom=.25,wspace=.47)
fig.suptitle("Atlas-defined Sertoli cells in four embryonic gonads",x=.08,y=.98,ha="left",fontweight="bold",fontsize=15)
handles=[Line2D([],[],marker='s',ls='',color=palette['deletion'],label='Deletion'),Line2D([],[],marker='o',ls='',color=palette['control'],label='Control'),Line2D([],[],marker='o',ls='',mfc='white',mec='#444',label='Open marker in A: depth-standardized')]
fig.legend(handles=handles,loc='lower left',bbox_to_anchor=(.07,.005),frameon=False,ncol=3,fontsize=9)
fig.savefig(root.parent/"animal-results.png",dpi=170,facecolor="white")
