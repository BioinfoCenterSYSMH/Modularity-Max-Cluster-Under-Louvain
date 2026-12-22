"""V2 numerical spot checks on newly computed V3 partitions."""
from scipy.spatial.distance import cdist
from sklearn.metrics import davies_bouldin_score, silhouette_score
from base import CACHE, OUT, CFG, F, pd, np, make_graph, csv, db_score, perf_counter, point, save


def pilot():
    records=[]
    for case in [*CFG["cohorts"],"har_stride2"]:
        x,ids,_,graph,stats=make_graph(case,20)
        path=OUT/"paths"/(case+"_k20")
        matrix=np.load(CACHE/(case+"_k20")/"members.npy",mmap_mode="r")
        candidates=csv(path/"candidates.csv")
        d=cdist(x,x)
        for g in (2,10,50,100):
            row=candidates.loc[(candidates.n_clusters-g).abs().idxmin()]
            z=matrix[row.matrix_row]
            start=perf_counter()
            db,status=db_score(x,z)
            elapsed=perf_counter()-start
            refdb=davies_bouldin_score(x,z)
            groups=[x[z==i] for i in np.unique(z)]
            centers=np.array([a.mean(axis=0) for a in groups])
            scatter=np.array([np.linalg.norm(a-c,axis=1).mean() for a,c in zip(groups,centers)])
            dist=cdist(centers,centers)
            np.fill_diagonal(dist,np.inf)
            direct=((scatter[:,None]+scatter)/dist).max(axis=1).mean()
            assert status=="ok" and abs(db-direct)<1e-12 and abs(db-refdb)<1e-7
            s=silhouette_score(d,z,metric="precomputed")
            assert abs(s-float(row.silhouette))<1e-12
            records.append(dict(dataset=case,clusters=int(row.n_clusters),db_seconds=elapsed,
                direct_error=abs(db-direct),db_abs_error=abs(db-refdb),silhouette_abs_error=abs(s-float(row.silhouette))))
        for r in [F(0),F(1),F(1,2)]:
            z,_=point(graph,ids,20,r)
            assert len(z)==len(ids)
    save(pd.DataFrame(records),OUT/"logs/pilot.csv")
    print("Pilot passed",len(records),"checks")
if __name__=="__main__":
    pilot()
