"""Rebuild graph paths, validate caches before reuse and score unlabeled partitions."""
import os
import random
from scipy.spatial.distance import cdist
from sklearn.metrics import davies_bouldin_score
from base import (CFG, OUT, CACHE, old, np, pd, F, make_graph, invoke, point, lengths,
                  case_id, path_dir, measure, sha, eligible, db_score, save, csv, perf_counter)


def verify_probes(graph,ids,perm,k,segments,matrix,indices,exact,seed):
    rng=random.Random(CFG["validation_seed"]+k+seed)
    endpoints=sorted({a for a,_,_,_,_ in segments})
    points={F(0),F(6),endpoints[-1],endpoints[-1]+1}
    points.update(rng.sample(endpoints,min(8,len(endpoints))))
    points.update(a for a,b,_,_,_ in segments if a==b)
    for a,b,_,_,_ in rng.sample([s for s in segments if s[1] and s[0]<s[1]],8):
        points.add(a+(b-a)*F(rng.randrange(1,100000),100000))
    probes=sorted(points)
    answers=old.query_grid(segments,probes)
    log=[]
    for r,p in zip(probes,answers):
        z,q=point(graph,ids[perm],k,r)
        mapped=old.canonical(z[np.argsort(perm)])
        assert np.array_equal(mapped,matrix[indices[p]]) and F(q)==F(exact[p]), (p,r)
        log.append(dict(resolution=str(r),partition=p,classification="boundary" if r in endpoints else "interior"))
    return log


def build(case,k,seed=0):
    key=case_id(case,k,seed)
    directory=path_dir(key)
    directory.mkdir(parents=True,exist_ok=True)
    cache=CACHE/key
    cache.mkdir(exist_ok=True)
    member_file=cache/"members.npy"
    meta=directory/"manifest.json"
    if meta.exists():
        spec=old.read(meta)
        assert spec["fingerprint"]==os.environ["MML_FINGERPRINT"]
        for folder,items in ((cache,spec["cache_files"]),(directory,spec["artifacts"])):
            for name,h in items.items():
                assert old.file_hash(folder/name)==h, name
        print("reuse",key,flush=True)
        return
    print("start",key,flush=True)
    start=perf_counter()
    x,ids,perm,graph,stats=make_graph(case,k,seed,save_inputs=True)
    info=dict(fingerprint=os.environ["MML_FINGERPRINT"],dataset=case,k=k,seed=seed,graph=stats,graph_seconds=perf_counter()-start)
    save(pd.DataFrame(dict(position=np.arange(len(ids)),original_index=perm,sample_id=ids[perm])),directory/"vertices.csv")
    with measure(info):
        result=invoke(graph,ids[perm],k,workers=CFG["workers"])
    info["settings"]=result.settings
    print("enumerated",key,len(result.scores),info["wall_s"],flush=True)
    segments=old.parse_intervals(result.intervals)
    save(result.intervals,directory/"intervals.csv")
    names=result.scores.partition.tolist()
    matrix=np.lib.format.open_memmap(member_file,mode="w+",dtype="<i4",shape=(len(names),len(ids)))
    index={p:j for j,p in enumerate(names)}
    inverse=np.argsort(perm)
    hashes={}
    for p in names:
        vec=old.canonical(result.partitions[p].to_numpy()[inverse])
        h=sha(vec)
        assert h not in hashes, "duplicate native partition"
        hashes[h]=p
        matrix[index[p]]=vec
    matrix.flush()
    assert set(names)=={s[-1] for s in segments}
    frame=result.scores.set_index("partition")
    assert np.array_equal(matrix.max(axis=1)+1,frame.n_clusters.to_numpy())
    frame["sha256"]=list(hashes.keys())
    frame["matrix_row"]=np.arange(len(names))
    info.update(matrix_sha256=old.file_hash(member_file),intervals=len(segments),unique=len(names),
        eligible=int(frame.n_clusters.map(eligible).sum()),isolated_intervals=sum(a==b for a,b,*_ in segments),
        min_clusters=int(frame.n_clusters.min()),max_clusters=int(frame.n_clusters.max()))
    q=frame.modularity_exact.to_dict()
    del result
    unrestricted = k==20 and not seed
    if unrestricted and case!="har_stride2":
        w={}
        with measure(w):
            limited=invoke(graph,ids,k,"6",CFG["workers"])
        w["settings"]=limited.settings
        target=directory/"window"
        save(limited.intervals,target/"intervals.csv")
        short=limited.scores.copy()
        z=np.stack([old.canonical(limited.partitions[p]) for p in short.partition])
        np.save(cache/"window.npy",z)
        short["matrix_row"]=np.arange(len(z))
        short["sha256"]=[sha(row) for row in z]
        save(short,target/"candidates.csv")
        assert short.sha256.is_unique
        mapping={row.partition:hashes[row.sha256] for row in short.itertuples()}
        for row in short.itertuples():
            p=mapping[row.partition]
            assert np.array_equal(z[row.matrix_row],matrix[index[p]])
            assert F(q[p])==F(row.modularity_exact)
        win=[(F(r.lower),F(r.upper),r.lower_closed,r.upper_closed,mapping[r.partition])
             for r in limited.intervals.itertuples()]
        assert lengths(win)==lengths(segments,F(6))
        w.update(unique=len(short),intervals=len(win),matrix_sha256=old.file_hash(cache/"window.npy"))
        info["window"]=w
        del limited
    checks=verify_probes(graph,ids,perm,k,segments,matrix,index,q,seed)
    save(pd.DataFrame(checks),directory/"point_checks.csv")
    info["point_checks"]=len(checks)
    info["cache_silhouette"]=False
    start=perf_counter()
    d=None
    if not seed:
        d=cdist(x,x)
    frame["silhouette"]=np.nan
    frame["davies_bouldin"]=np.nan
    frame["db_status"]="outside 2-101" if not seed else "order analysis: Q and width only"
    for j,p in enumerate(names):
        z=matrix[j]
        g=frame.at[p,"n_clusters"]
        if seed:
            continue
        if unrestricted or eligible(g):
            frame.at[p,"silhouette"]=old.silhouette(d,np.arange(len(x)),z)
        if j%1000==0:
            print("scores",key,j,len(names),flush=True)
        if not eligible(g):
            continue
        score,status=db_score(x,z)
        frame.at[p,"db_status"]=status
        frame.at[p,"davies_bouldin"]=score
    info["score_seconds"]=perf_counter()-start
    if not seed:
        valid=frame.dropna(subset=["davies_bouldin"])
        probes=list(dict.fromkeys([valid.davies_bouldin.idxmin(),valid.index[0],valid.index[len(valid)//2],valid.index[-1]]))
        errors=[abs(davies_bouldin_score(x,matrix[index[p]])-frame.at[p,"davies_bouldin"]) for p in probes]
        assert max(errors)<1e-7
        info["db_sklearn_max_error"]=max(errors)
        info["db_degenerate"]=int(frame.db_status.isin(["zero scatter in every cluster","coincident centroids"]).sum())
    save(frame.reset_index(),directory/"candidates.csv")
    info["artifacts"]={p.relative_to(directory).as_posix():old.file_hash(p) for p in directory.rglob("*.csv")}
    info["cache_files"]={p.name:old.file_hash(p) for p in cache.iterdir() if p.is_file()}
    old.dump(meta,info)
    print("verified",key,info["eligible"],flush=True)
