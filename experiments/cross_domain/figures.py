"""Appendix figures. Only the optional Digits thumbnails reload images; all other marks come from exported tables."""
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.ticker import PercentFormatter
import numpy as np
import pandas as pd
from sklearn.datasets import load_digits
from common import CASES, RESULT, read

LABELS={"digits":"Digits", "har":"HAR · official test", "har_stride2":"HAR · alternate windows"}
SHORT=["r = 1","1","0.1","0.01","[0, 6]","[0, ∞)"]
COLORS=["#005f73","#b74b28","#596397"]
ACTIVITY=["Walk","Walk upstairs","Walk downstairs","Sit","Stand","Lie"]
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":9,"svg.fonttype":"none","svg.hashsalt":"MML-cross-domain",
                     "axes.spines.top":False,"axes.spines.right":False,"axes.labelcolor":"#24343a",
                     "axes.titleweight":"bold","axes.titlelocation":"left","figure.facecolor":"white"})


def save(fig, name, directory):
    fig.savefig(directory/(name+".svg"),bbox_inches="tight",metadata={"Date":None})
    plt.close(fig)


def draw():
    directory=RESULT/"figures"
    directory.mkdir(exist_ok=True)
    data=[]
    fig,axes=plt.subplots(1,3,figsize=(12.6,3.6),layout="constrained",sharey=True)
    for ax,case,color in zip(axes,CASES,COLORS):
        frame=pd.read_csv(RESULT/case/"coverage.csv").iloc[:4].copy()
        data.append(frame.assign(dataset=case))
        ax.plot(frame.queries,100*frame.coverage,marker="o",lw=2,color=color)
        for r in frame.itertuples():
            ax.annotate(f"{r.candidates}/{r.denominator}",(r.queries,r.coverage*100),
                        xytext=(0,8),textcoords="offset points",ha="center",fontsize=8)
        ax.set(xscale="log",xlim=(.55,1050),ylim=(-5,112),xlabel="Resolution queries",title=LABELS[case])
        ax.set_xticks([1,7,61,601],labels=["1","7","61","601"])
        ax.yaxis.set_major_formatter(PercentFormatter(100,0))
        ax.grid(axis="y",alpha=.2)
    axes[0].set_ylabel("Distinct partitions covered in [0, 6]")
    fig.suptitle("Resolution-grid coverage",fontsize=15,weight="bold")
    save(fig,"01_coverage",directory)
    pd.concat(data).to_csv(directory/"01_coverage.csv",index=False)

    selections=[]
    fig,axes=plt.subplots(2,3,figsize=(13,6.1),layout="constrained")
    for col,(case,color) in enumerate(zip(CASES,COLORS)):
        selected=pd.read_csv(RESULT/case/"selection.csv").query("criterion=='silhouette'").copy()
        selections.append(selected.assign(dataset=case))
        ax,ar=axes[:,col]
        pos=np.arange(len(selected))
        ax.plot(pos,selected.silhouette,marker="o",lw=1.5,color=color)
        ax.set_title(LABELS[case])
        ax.set_ylabel("Mean silhouette")
        ar.plot(pos,selected["ari_digit" if case=="digits" else "ari_activity"],marker="o",lw=1.5,color=color,
                label="Digit" if case=="digits" else "Activity")
        if case!="digits":
            ar.plot(pos,selected.ari_subject,marker="s",ls="--",lw=1.2,color="#596169",label="Subject")
        ar.set_ylim(-.06,1.02)
        ar.set_ylabel("Post hoc ARI")
        ar.legend(frameon=False,loc="best",fontsize=8)
        for a in (ax,ar):
            a.set_xticks(pos,labels=SHORT,fontsize=8)
            a.grid(axis="y",alpha=.2)
            a.axvline(3.5,ls=":",color="#8b999c")
        ar.set_xlabel("Fixed r   /   grid step   /   full path range")
    fig.suptitle("Partitions selected by feature-space silhouette",fontsize=15,weight="bold")
    save(fig,"02_blind_selection",directory)
    pd.concat(selections,ignore_index=True).to_csv(directory/"02_blind_selection.csv",index=False)

    panels=[]
    for case in CASES:
        winner=next(s for s in selections if s.dataset.iloc[0]==case).query("method=='halfline'").iloc[0]
        for category in (["digit"] if case=="digits" else ["activity","subject"]):
            frame=pd.read_csv(RESULT/case/f"composition_{category}_{winner.partition}.csv",index_col=0)
            panels.append((case,category,winner.partition,frame))
    fig=plt.figure(figsize=(14.8,7.1),layout="constrained")
    grid=fig.add_gridspec(2,3,width_ratios=[1.25,1,1])
    slots=[fig.add_subplot(location) for location in (grid[:,0],grid[0,1],grid[1,1],grid[0,2],grid[1,2])]
    records=[]
    for ax,(case,category,p,frame) in zip(slots,panels):
        pct=frame.to_numpy()/frame.sum(axis=1).to_numpy()[:,None]
        im=ax.imshow(pct,cmap="Blues",vmin=0,vmax=1,aspect="auto",interpolation="nearest")
        for i,row in enumerate(frame.index):
            for j,group in enumerate(frame.columns):
                count=int(frame.iloc[i,j])
                records.append(dict(dataset=case,partition=p,category=category,label=row,cluster=group,count=count,
                                    within_label_fraction=pct[i,j]))
                if count and len(frame.columns)<=22:
                    ax.text(j,i,str(count),ha="center",va="center",fontsize=8,color="white" if pct[i,j]>.55 else "#162d3a")
        ax.set_xticks(range(len(frame.columns)),labels=frame.columns,fontsize=8)
        ax.set_yticks(range(len(frame)),labels=ACTIVITY if category=="activity" else frame.index,fontsize=8)
        ax.set(xlabel="Cluster",ylabel=category.capitalize(),title=LABELS[case]+" · "+p)
    fig.colorbar(im,ax=slots,shrink=.6,label="Fraction within each row")
    fig.suptitle("Composition of the silhouette winner on the full half-line",fontsize=15,weight="bold")
    save(fig,"03_composition",directory)
    pd.DataFrame(records).to_csv(directory/"03_composition.csv",index=False)

    examples=pd.read_csv(RESULT/"digits/image_examples.csv")
    if len(examples):
        # Identical window and half-line assignments share one row of images.
        unique=examples.drop_duplicates(["grid_partition","path_partition","sample_id"])
        pairs=list(unique.groupby(["grid_partition","path_partition"],sort=False))
        fig,axes=plt.subplots(len(pairs),8,figsize=(12,2.25*len(pairs)),squeeze=False,layout="constrained")
        images=load_digits().images
        for row,((grid,path),samples) in enumerate(pairs):
            for ax,r in zip(axes[row],samples.itertuples()):
                ax.imshow(images[r.sample_id],vmin=0,vmax=16,cmap="gray_r",interpolation="nearest")
                ax.set_title(f"ID {r.sample_id} · digit {r.digit}",fontsize=8)
                ax.set_xlabel(f"{grid}: {r.grid_cluster}  /  {path}: {r.path_cluster}",fontsize=8)
                ax.set_xticks([])
                ax.set_yticks([])
            for ax in axes[row,len(samples):]:
                ax.axis("off")
        fig.suptitle("Digits whose set of cluster peers changed",fontsize=14,weight="bold")
        save(fig,"04_digits_examples",directory)
        examples.to_csv(directory/"04_digits_examples.csv",index=False)
