"""Post hoc only. All requested blind choices are frozen before loading reference labels."""
from fractions import Fraction as F
from collections import defaultdict
import json
from sklearn.metrics import adjusted_rand_score
from sklearn.datasets import load_digits
from base import (CACHE, OUT, DATA, SCOPE, METRICS, CFG, old, np, pd, save, csv, case_id,
                  path_dir, eligible, sha, winners, perf_counter)
from blind import load_candidates


def ari_fraction(z,y,pairs_truth):
    g=int(z.max())+1
    counts=np.bincount(y*g+z,minlength=g*(int(y.max())+1)).reshape(-1,g)
    def pairs(a):
        return int(np.sum(a*(a-1),dtype=np.int64))//2
    joint,pred,total=pairs(counts),pairs(counts.sum(axis=0)),len(y)*(len(y)-1)//2
    return F(2*(total*joint-pred*pairs_truth),total*(pred+pairs_truth)-2*pred*pairs_truth)


def labels(case,ids):
    if case=="digits":
        y=load_digits().target
        assert np.array_equal(ids,np.arange(len(y)))
    else:
        y=old.har_file("test/y_test.txt",int)-1
        if case=="har_stride2":
            subjects=old.har_file("test/subject_test.txt",int)
            keep=pd.Series(subjects).groupby(subjects).cumcount().to_numpy()%2==0
            assert np.array_equal(ids,np.flatnonzero(keep))
        else:
            assert np.array_equal(ids,np.arange(len(y)))
    return y[ids].astype(np.int64)


def evaluate_one(key):
    t0=perf_counter()
    info,rows,segments=load_candidates(key)
    case,k,seed=info["dataset"],info["k"],info["seed"]
    context=dict(dataset=case,k=k,seed=seed,key=key)
    folder=OUT/"blind"/key
    choices=csv(folder/"selection.csv")
    choices=choices[choices.eligibility.isin([SCOPE,"unrestricted"])]
    pools={m:set(g.partition) for m,g in csv(folder/"pools.csv").groupby("method")}
    cov=csv(folder/"coverage.csv").to_dict("records") if (folder/"coverage.csv").exists() else []
    file=CACHE/key/"members.npy"
    assert old.file_hash(file)==info["matrix_sha256"]
    matrix=np.load(file,mmap_mode="r")
    graph=info["graph"]
    mapping=csv(path_dir(key)/"vertices.csv")
    ids=mapping.sort_values("original_index").sample_id.to_numpy()
    assert old.digest(ids,"<i8")==graph["row_id_sha256"]
    assert np.array_equal(mapping.original_index,np.random.default_rng(seed).permutation(len(ids)) if seed else np.arange(len(ids)))
    y=labels(case,ids)
    totals=np.bincount(y)
    truth=int(np.sum(totals*(totals-1))//2)
    ari={p:ari_fraction(matrix[r.matrix_row],y,truth) for p,r in rows.items()}
    for p in set(choices.partition)|{max(ari,key=ari.get)}:
        z=matrix[rows[p].matrix_row]
        assert abs(float(ari[p])-adjusted_rand_score(y,z))<1e-14 and sha(z)==rows[p].sha256
    save(pd.DataFrame([dict(partition=p,ari=float(a),ari_exact=str(a)) for p,a in ari.items()]),OUT/"posthoc"/(key+".csv"))
    if k==20 and not seed:
        prior=csv(DATA/case/"posthoc_candidates.csv")
        check="ari_digit" if case=="digits" else "ari_activity"
        assert all(abs(float(ari[p])-v)<1e-13 for p,v in zip(prior.partition,prior[check]))
        past=csv(DATA/case/"selection.csv")
        for r in past.itertuples():
            blind=choices[(choices.method==r.method)&(choices.criterion==r.criterion)&(choices.eligibility=="unrestricted")]
            assert r.sha256 in set(blind.sha256)
        for r in csv(DATA/case/"coverage.csv").itertuples():
            assert len(pools[r.method])==r.candidates
    oracles=[]
    def oracle(pool):
        best=max(ari[p] for p in pool)
        return best,sorted((p for p in pool if ari[p]==best),key=lambda p:rows[p].sha256)
    lookups={}
    for method,pool in pools.items():
        for rule in (SCOPE,"unrestricted"):
            sub={p for p in pool if eligible(rows[p].n_clusters) or rule=="unrestricted"}
            best,tied=oracle(sub)
            lookups[method,rule]=(best,tied)
            for rank,p in enumerate(tied):
                oracles.append(dict(**context,method=method,eligibility=rule,eligible=len(sub),partition=p,
                    sha256=rows[p].sha256,n_clusters=rows[p].n_clusters,ari=float(best),ari_exact=str(best),
                    ties=len(tied),display=rank==0))
    best_sets={(m,rule,c):set(g.partition) for (m,rule,c),g in choices.groupby(["method","eligibility","criterion"])}
    for item in cov:
        m=item["method"]
        target="halfline" if m=="halfline" else "window"
        item["eligible_unique"]=sum(eligible(rows[p].n_clusters) for p in pools[m])
        item["eligible_reference"]=sum(eligible(rows[p].n_clusters) for p in pools[target])
        for c in ("modularity","silhouette","davies_bouldin","oracle"):
            optimal=set(lookups[target,SCOPE][1]) if c=="oracle" else best_sets[target,SCOPE,c]
            recovered=pools[m]&optimal
            item.update({f"{c}_hit_any":bool(recovered),f"{c}_hit_all":recovered==optimal,
                         f"{c}_hit_count":len(recovered),f"{c}_tied_total":len(optimal),
                         f"{c}_optimum_coverage":len(recovered)/len(optimal)})
    selected=[]
    gaps=[]
    for choice in choices.to_dict("records"):
        m,c,rule=choice["method"],choice["criterion"],choice["eligibility"]
        p=choice["partition"]
        target="halfline" if m=="halfline" else "window"
        assert pools[m]<=pools[target]
        def domain(method):
            return {q for q in pools[method] if (rule=="unrestricted" or eligible(rows[q].n_clusters))
                    and (c!="silhouette" or rows[q].silhouette!="")
                    and (c!="davies_bouldin" or rows[q].davies_bouldin!="")}
        actual,reference=domain(m),domain(target)
        assert p in actual and actual<=reference and len(actual)==choice["eligible"]
        own=oracle(actual)[0]
        full=oracle(reference)[0]
        search=full-own
        selection=own-ari[p]
        total=full-ari[p]
        assert search>=0 and selection>=0 and total==search+selection
        tied_values=[ari[q] for q in best_sets[m,rule,c]]
        selected.append(dict(**choice,ari=float(ari[p]),tied_ari_min=float(min(tied_values)),
            tied_ari_max=float(max(tied_values)),agrees_exhaustive=p in best_sets[target,rule,c]))
        gaps.append(dict(**context,method=m,resolution_range=choice["resolution_range"],criterion=c,eligibility=rule,
            partition=p,display=choice["display"],eligible=len(actual),ari=float(ari[p]),sample_oracle=float(own),
            reference_oracle=float(full),search_gap=float(search),selection_gap=float(selection),total_gap=float(total),
            identity_exact=True))
    restricted=[r for r in selected if r["eligibility"]==SCOPE and r["method"]=="halfline" and r["display"]]
    upper=lookups["halfline",SCOPE]
    all_upper=lookups["halfline","unrestricted"]
    graph_row=dict(**context,n=graph["n"],edges=graph["edges"],components=graph["components"],isolated=graph["isolated_nodes"],
        min_clusters=info["min_clusters"],max_clusters=info["max_clusters"],intervals=info["intervals"],unique=info["unique"],
        eligible=info["eligible"],full_oracle=float(all_upper[0]),full_oracle_clusters=rows[all_upper[1][0]].n_clusters,
        restricted_oracle=float(upper[0]),restricted_oracle_clusters=rows[upper[1][0]].n_clusters,
        enumeration_s=info["settings"]["timings"]["enumeration_seconds"],mml_wall_s=info["wall_s"],peak_rss_mib=info["peak_rss_mib"],
        **{r["criterion"]+"_ari":r["ari"] for r in restricted})
    validation=dict(**context,path_verified=True,verified_queries=sum(int(float(r["actual_queries"] or 0)) for r in cov),
        probes=info["point_checks"],zero_width=info["isolated_intervals"],graph_sha=graph["csr_sha256"],
        v1_matched=info.get("V1_all_members_Q_intervals_equal","not applicable"),
        db_degenerate=info.get("db_degenerate","not scored"),max_db_error=info.get("db_sklearn_max_error","not scored"),
        blind_hash=True,ari_alignment=True,exact_gaps=len(gaps),status="passed")
    runtime=[dict(**context,stage="full path",workers=CFG["workers"],wall_s=info["wall_s"],peak_rss_mib=info["peak_rss_mib"]),
        dict(**context,stage="graph and features",workers=1,wall_s=info["graph_seconds"]),
        dict(**context,stage="internal rescoring",workers=1,wall_s=info["score_seconds"]),
        dict(**context,stage="post hoc checks and ARI",workers=1,wall_s=perf_counter()-t0)]
    runtime.extend(dict(**context,stage=r["method"],workers=r["workers"],wall_s=r["wall_s"],peak_rss_mib=r["peak_rss_mib"])
                   for r in cov if r["method"]!="halfline")
    return dict(coverage_summary=cov,criterion_selection=selected,oracle_ari=oracles,ari_gap_decomposition=gaps,
                graph_sensitivity=[graph_row],validation_summary=[validation],runtime_summary=runtime)


def evaluate(keys):
    for key in keys:
        folder=OUT/"blind"/key
        for name,h in old.read(folder/"freeze.json").items():
            assert old.file_hash(folder/name)==h
    aggregate=defaultdict(list)
    for key in keys:
        for name,records in evaluate_one(key).items():
            aggregate[name].extend(records)
    results={name:pd.DataFrame(records) for name,records in aggregate.items()}
    graph=results["graph_sensitivity"]
    for case in CFG["cohorts"]:
        sub=results["validation_summary"].query("dataset==@case and seed==0")
        assert len(set(sub.graph_sha))==len(sub)
    order=graph[(graph.k==20)&(graph.dataset!="har_stride2")].copy()
    for field in ["unique","full_oracle","restricted_oracle","modularity_ari","longest_ari"]:
        base=order[order.seed==0].set_index("dataset")[field]
        order["delta_"+field]=order[field]-order.dataset.map(base)
    results["node_order_sensitivity"]=order.dropna(axis=1,how="all")
    results["graph_sensitivity"]=graph[(graph.seed==0)&(graph.dataset!="har_stride2")]
    selections=results["criterion_selection"]
    main=selections[selections.eligibility==SCOPE]
    assert (main.eligible==main.common_valid).all()
    results["common_valid_selection"]=main
    results["har_stride2_sensitivity"]=results["ari_gap_decomposition"].query("dataset=='har_stride2'")
    coverage=results["coverage_summary"]
    if len(coverage):
        results["adaptive_search_summary"]=coverage[coverage.method.str.startswith("adaptive")]
    for name,frame in results.items():
        if len(frame):
            save(frame,OUT/(name+".csv"))
    print("Evaluated",len(keys),"paths and",len(selections),"selections")
