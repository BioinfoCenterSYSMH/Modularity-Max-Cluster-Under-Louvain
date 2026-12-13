"""Blind stage: read graphs, search traces and internal scores only."""
import json
from base import (old, F, np, pd, CFG, OUT, DATA, WINDOW, HALF, SCOPE, METRICS, csv, save,
                  lengths, eligible, winners, case_id, path_dir)


def load_candidates(key):
    directory=path_dir(key)
    info=old.read(directory/"manifest.json")
    for file,h in info["artifacts"].items():
        assert old.file_hash(directory/file)==h
    df=csv(directory/"candidates.csv")
    rows={row.partition:row for row in df.itertuples()}
    seg=old.parse_intervals(csv(directory/"intervals.csv"))
    return info,rows,seg


def verify_search(case,rows,segments,reference):
    pools={}
    timings={}
    for path in sorted((OUT/"queries").glob(f"{case}_*.json")):
        entry=old.read(path)
        method=entry["method"]
        assert entry["trace_sha256"]==old.file_hash(path.with_suffix(".csv"))
        trace=csv(path.with_suffix(".csv"))
        radii=list(map(F,trace.resolution))
        assert all(0<=r<=6 for r in radii) and len(set(radii))==len(radii)==entry["queries"]
        if method in old.GRIDS:
            assert radii==old.GRIDS[method]
        else:
            from search import sample
            observed=dict(zip(radii,trace.sha256))
            replay,why=sample(list(map(F,CFG["initial_resolutions"])),observed.__getitem__,entry["budget"],True,F(CFG["minimum_width"]))
            assert replay==list(zip(map(str,radii),trace.sha256)) and why==entry["termination"]
        expected=dict(zip(sorted(radii),old.query_grid(segments,sorted(radii))))
        for r,h,q in zip(radii,trace.sha256,trace.modularity_exact):
            item=rows[expected[r]]
            assert item.sha256==h and F(item.modularity_exact)==F(q)
        pools[method]=set(expected.values())
        assert pools[method]<=reference
        timings[method]=entry
    assert set(pools)==set(old.GRIDS)|{f"adaptive_{b}" for b in CFG["adaptive_budgets"]}
    return pools,timings


def criterion_value(row,metric,widths):
    if metric=="modularity":
        return F(row.modularity_exact)
    if metric=="longest":
        return widths[row.partition][0]
    raw=getattr(row,metric)
    return float(raw) if raw!="" and np.isfinite(float(raw)) else None


def select(key):
    info,rows,segments=load_candidates(key)
    case,k,seed=info["dataset"],info["k"],info["seed"]
    primary=k==20 and not seed and case in CFG["cohorts"]
    axis=lengths(segments)
    width_maps={"halfline":axis}
    pools={"halfline":set(rows)}
    timings={"halfline":info}
    if primary or case=="har_stride2":
        width_maps["window"]=lengths(segments,F(6))
        pools["window"]=set(width_maps["window"])
    if primary:
        sampled,times=verify_search(case,rows,segments,pools["window"])
        timings.update(times)
        timings["window"]=info["window"]
        pools.update(sampled)
    elif case=="har_stride2":
        for method,points in old.GRIDS.items():
            pools[method]=set(old.query_grid(segments,points))
    meta=dict(dataset=case,k=k,seed=seed,key=key)
    choices=[]
    coverage=[]
    members=[]
    for method,pool in pools.items():
        scope="halfline" if method=="halfline" else "window"
        reference=pools[scope]
        widths=width_maps[scope]
        assert pool and pool<=reference
        context=dict(**meta,method=method,resolution_range=HALF if scope=="halfline" else WINDOW)
        sampled=method not in width_maps
        if primary:
            t=timings[method]
            coverage.append(dict(**context,query_budget=t.get("budget"),actual_queries=t.get("queries"),
                termination=t.get("termination","exact path"),unique=len(pool),attainable=len(reference),
                missed=len(reference-pool),coverage=len(pool)/len(reference),miss_rate=1-len(pool)/len(reference),
                outside_window_only=len(pools["halfline"]-pools["window"]) if method=="halfline" else None,
                wall_s=t["wall_s"],peak_rss_mib=t["peak_rss_mib"],workers=t.get("workers",CFG["workers"])))
        members.extend(dict(**context,partition=p) for p in sorted(pool))
        for rule in ([SCOPE,"unrestricted"] if k==20 and not seed else [SCOPE]):
            metrics=["modularity","longest"] if seed else METRICS
            if rule=="unrestricted":
                metrics=["modularity","silhouette"]
            if sampled:
                metrics=[m for m in metrics if m!="longest"]
            candidates={p for p in pool if rule=="unrestricted" or eligible(rows[p].n_clusters)}
            values={m:{p:criterion_value(rows[p],m,widths) for p in candidates} for m in metrics}
            valid={m:{p:v for p,v in scores.items() if v is not None} for m,scores in values.items()}
            common=set.intersection(*(set(v) for v in valid.values()))
            for m,scores in valid.items():
                if not scores:
                    choices.append(dict(**context,criterion=m,eligibility=rule,eligible=0,reason="no eligible scores"))
                    continue
                tied=sorted(winners(scores,m),key=lambda p:rows[p].sha256)
                for rank,p in enumerate(tied):
                    width,intervals=widths[p]
                    choices.append(dict(**context,criterion=m,eligibility=rule,eligible=len(scores),
                        common_valid=len(common),partition=p,sha256=rows[p].sha256,n_clusters=rows[p].n_clusters,
                        value=float(scores[p]),exact_value=str(scores[p]),intervals=intervals,longest_width=str(width),
                        interval_source="post hoc annotation" if sampled else "exact path",
                        ties=len(tied),display=rank==0,reason=""))
    folder=OUT/"blind"/key
    for name,data in (("selection",choices),("coverage",coverage),("pools",members)):
        if data:
            save(pd.DataFrame(data),folder/(name+".csv"))
    old.dump(folder/"freeze.json",{p.name:old.file_hash(p) for p in folder.glob("*.csv")})
    print(key,"blind choices",len(choices),flush=True)
