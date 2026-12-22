"""Vector manuscript panels and tidy source tables from validated exports."""
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.patches import Rectangle


from base import OUT, CACHE, old, sha, SCOPE, METRICS, csv, save, np, pd

COLORS={"digits":"#00699e","har":"#be5100"}
LABELS={"digits":"Digits","har":"HAR"}
STYLE={"digits":"o","har":"s"}
DARK="#202831"
METHODS=["grid_1","grid_0.1","grid_0.01","adaptive_61","adaptive_601","window"]
CRITERIA=METRICS+["oracle"]
NAMES=["Modularity","Silhouette","Davies–Bouldin","Longest interval","Post hoc maximum"]
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":7.4,"axes.titlesize":8.6,
    "axes.titleweight":"bold","axes.titlelocation":"left","axes.labelcolor":DARK,"text.color":DARK,
    "xtick.color":DARK,"ytick.color":DARK,"axes.edgecolor":"#89949d","axes.linewidth":.55,
    "axes.spines.top":False,"axes.spines.right":False,"axes.spines.left":False,
    "xtick.major.size":2.4,"ytick.major.size":0,"ytick.major.pad":4,"svg.fonttype":"none",
    "svg.hashsalt":"mml-supplement-v2","pdf.fonttype":42,"figure.facecolor":"white"})


def sources():
    src=OUT/"figure_source_data"
    coverage=csv(OUT/"coverage_summary.csv")
    a=coverage[coverage.method.isin(METHODS)].copy()
    assert len(a)==12
    save(a,src/"a.csv")
    selections=csv(OUT/"criterion_selection.csv")
    sel=selections.query("eligibility==@SCOPE and seed==0 and k==20 and method=='halfline' and display and dataset!='har_stride2'")
    oracle=csv(OUT/"oracle_ari.csv")
    best=oracle.query("eligibility==@SCOPE and seed==0 and k==20 and method=='halfline' and display and dataset!='har_stride2'")
    columns=["dataset","criterion","partition","n_clusters","ari","ties","sha256"]
    b=pd.concat([sel[columns],best.assign(criterion="oracle")[columns]],ignore_index=True)
    save(b,src/"b.csv")
    p=sel.query("dataset=='har' and criterion=='silhouette'").iloc[0]
    path=OUT/"paths/har_k20"
    row=csv(path/"candidates.csv").set_index("partition").loc[p.partition]
    z=np.load(CACHE/"har_k20/members.npy",mmap_mode="r")[row.matrix_row]
    assert sha(z)==p.sha256 and p.n_clusters==2
    table=pd.crosstab(old.har_file("test/y_test.txt",int),z)
    labels=["Walking","Walking upstairs","Walking downstairs","Sitting","Standing","Laying"]
    composition=[]
    for activity,row in table.iterrows():
        for group,count in row.items():
            composition.append(dict(activity=labels[activity-1],activity_id=activity,cluster=int(group),count=count,
                total=int(row.sum()),percent=100*count/row.sum(),partition=p.partition,eligibility=SCOPE))
    c=pd.DataFrame(composition)
    assert c["count"].sum()==int(csv(OUT/"graph_sensitivity.csv").query("dataset=='har' and k==20").n.iloc[0])
    save(c,src/"c.csv")
    d=csv(OUT/"graph_sensitivity.csv").sort_values(["dataset","k"])
    assert len(d)==6
    save(d,src/"d.csv")
    save(coverage[coverage.method.isin(["grid_0.1","grid_0.01","adaptive_61","adaptive_601"])][
        ["dataset","k","method","actual_queries","unique","attainable","coverage","missed"]],
         OUT/"tables/Table_Sx_a.csv")
    table_b=sel[["dataset","k","criterion","n_clusters","ari","eligible","ties"]].merge(
        d[["dataset","k","n","unique","restricted_oracle"]],on=["dataset","k"])
    table_b["ari_gap"]=table_b.restricted_oracle-table_b.ari
    save(table_b[["dataset","n","k","unique","eligible","criterion","n_clusters","ari","restricted_oracle","ari_gap","ties"]],
         OUT/"tables/Table_Sx_b.csv")
    return a,b,c,d


def title(ax,letter,name):
    ax.set_title(name,pad=10)
    ax.text(-.045,1.025,letter,weight="bold",fontsize=11,transform=ax.transAxes,ha="right",va="bottom")


def coverage_plot(ax,a):
    title(ax,"a","Partition coverage in [0, 6]")
    labels=["Grid 1","Grid 0.1","Grid 0.01","Adaptive","Adaptive","MML"]
    ypos=np.arange(6)[::-1]
    for i,method in enumerate(METHODS):
        r=a[a.method==method].iloc[0]
        if method!="window":
            labels[i]+=f" ({int(float(r.actual_queries))})"
    ax.set_yticks(ypos,labels)
    ax.set_ylim(-.6,6.0)
    ax.set_xlim(-2,206)
    ax.set_xticks([0,50,100],["0","50","100"])
    ax.spines["bottom"].set_bounds(0,100)
    ax.text(50,-1.63,"Coverage (%)",ha="center",va="top")
    for x in [0,50,100]:
        ax.vlines(x,-.45,5.4,lw=.55,color="#dce1e5",zorder=0)
    for j,case in enumerate(COLORS):
        series=a[a.dataset==case].set_index("method").loc[METHODS]
        color=COLORS[case]
        ax.scatter(series.coverage*100,ypos+.14-j*.28,marker=STYLE[case],color=color,s=15,zorder=4)
        xpos=134+j*51
        ax.text(xpos,5.74,LABELS[case],color=color,ha="center",weight="bold")
        for y,r in zip(ypos,series.itertuples()):
            ax.text(xpos,y,f"{100*r.coverage:.1f} / {r.missed}",ha="center",va="center",fontsize=6.8)
    ax.text(160,-1.1,"% / missed",ha="center",fontsize=7)
    ax.axhline(.5,lw=.5,color="#ccd4da")


def quality_plot(ax,b):
    title(ax,"b","Agreement on the full path")
    y=np.arange(5)[::-1]
    ax.set_yticks(y,NAMES)
    ax.set_ylim(-.6,5)
    ax.set_xlim(0,1)
    ax.set_xticks(np.arange(0,1.01,.2))
    ax.grid(axis="x",lw=.5,color="#dce1e5")
    ax.set_axisbelow(True)
    ax.set_xlabel("Adjusted Rand index")
    ax.axhline(.5,lw=.6,color="#b5bfc5")
    for i,case in enumerate(COLORS):
        r=b[b.dataset==case].set_index("criterion").loc[CRITERIA]
        ax.scatter(r.ari.iloc[:-1],y[:-1]+.12-i*.24,color=COLORS[case],marker=STYLE[case],s=20,label=LABELS[case])
        ax.scatter(r.ari.iloc[-1],.12-i*.24,facecolor="white",edgecolor=COLORS[case],marker=STYLE[case],s=24,lw=1.1)
    ax.legend(loc="upper left",ncol=2,borderaxespad=0,frameon=False,handletextpad=.2,columnspacing=.7)


def composition_plot(ax,c):
    title(ax,"c","HAR silhouette selection")
    ax.set_xlim(-.5,1.5)
    ax.set_ylim(5.5,-.5)
    ax.set_xticks([0,1],["Cluster 0","Cluster 1"])
    ax.set_yticks(range(6),c.activity.drop_duplicates().tolist())
    ax.spines["bottom"].set_visible(False)
    ax.tick_params(axis="x",length=0)
    for r in c.itertuples():
        y=r.activity_id-1
        color="#15577c" if r.percent>=90 else "#9ecce1" if r.percent>=50 else "#e9f2f7"
        ax.add_patch(Rectangle((r.cluster-.5,y-.5),1,1,fc=color,ec="white",lw=1.0))
        ax.text(r.cluster,y,f"{r.percent:.1f}%",color="white" if r.percent>=90 else DARK,ha="center",va="center",fontsize=8)
    ax.axhline(2.5,color="white",lw=2)


def sensitivity_plot(ax,d):
    title(ax,"d","Effect of neighborhood size")
    ax.set_xlim(7,33)
    ax.set_ylim(.50,.96)
    ax.set_yticks([.5,.6,.7,.8,.9])
    ax.set_xticks([10,20,30])
    ax.set_xlabel("Number of neighbors (k)")
    ax.set_ylabel("Maximum attainable ARI")
    ax.grid(axis="y",color="#dce1e5",lw=.5)
    for case,color in COLORS.items():
        sub=d[d.dataset==case]
        ax.plot(sub.k,sub.full_oracle,color=color,lw=1.2,marker=STYLE[case],ms=4,label=LABELS[case])
        for row in sub.itertuples():
            ax.annotate(f"{row.full_oracle:.4f}",(row.k,row.full_oracle),xytext=(0,6),textcoords="offset points",
                        color=color,ha="center",fontsize=7)
    ax.legend(loc="center",ncol=2,frameon=False,handlelength=1.4,columnspacing=1.1)


def export(fig,name):
    folder=OUT/"figures"
    folder.mkdir(exist_ok=True)
    for ext in ("svg","pdf","png"):
        meta={"Date":None} if ext=="svg" else {"CreationDate":None} if ext=="pdf" else {}
        fig.savefig(folder/(name+"."+ext),dpi=600,metadata=meta)
    plt.close(fig)


def draw():
    data=sources()
    plots=[coverage_plot,quality_plot,composition_plot,sensitivity_plot]
    fig,axes=plt.subplots(2,2,figsize=(7.45,5.75))
    fig.subplots_adjust(left=.166,right=.97,top=.927,bottom=.082,wspace=.64,hspace=.49)
    for letter,plot,ax,table in zip("abcd",plots,axes.flat,data):
        plot(ax,table)
        single,sax=plt.subplots(figsize=(3.85,2.95))
        single.subplots_adjust(left=.34,right=.958,top=.87,bottom=.18)
        plot(sax,table)
        export(single,"panel_"+letter)
    export(fig,"Supplementary_Figure_Sx")


if __name__=="__main__":
    draw()
