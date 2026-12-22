"""Black-box query policies. No path, score or label table is read here."""
import heapq
import os
from base import CFG, OUT, F, old, pd, point, make_graph, measure, save, sha


def sample(points, ask, budget, refine=False, minimum=F(1,100000000)):
    seen={}
    trace=[]
    queue=[]
    def query(r):
        if r not in seen:
            seen[r]=ask(r)
            trace.append((str(r),seen[r]))
    def enqueue(a,b):
        if seen[a]!=seen[b] and b-a>minimum:
            heapq.heappush(queue,(-(b-a),a,b))
    for x in points:
        query(x)
    if refine:
        for a,b in zip(points,points[1:]):
            enqueue(a,b)
        while queue and len(trace)<budget:
            _,a,b=heapq.heappop(queue)
            mid=(a+b)/2
            query(mid)
            enqueue(a,mid)
            enqueue(mid,b)
    reason="budget exhausted" if len(trace)==budget else "no unequal endpoints above minimum width"
    return trace,reason


def run_search(case):
    _,ids,_,graph,_=make_graph(case,20)
    methods=dict(old.GRIDS)
    for budget in CFG["adaptive_budgets"]:
        methods[f"adaptive_{budget}"]=list(map(F,CFG["initial_resolutions"]))
    for method,points in methods.items():
        output=OUT/"queries"/f"{case}_{method}.csv"
        meta=output.with_suffix(".json")
        if meta.exists() and output.exists() and old.read(meta)["trace_sha256"]==old.file_hash(output):
            assert old.read(meta)["fingerprint"]==os.environ["MML_FINGERPRINT"]
            print("reuse",method,flush=True)
            continue
        adaptive=method.startswith("adaptive")
        budget=int(method.split("_")[-1]) if adaptive else len(points)
        info=dict(fingerprint=os.environ["MML_FINGERPRINT"],dataset=case,k=20,method=method,budget=budget,workers=1)
        exact={}
        def ask(r):
            z,q=point(graph,ids,20,r)
            exact[str(r)]=q
            return sha(z)
        with measure(info):
            trace,why=sample(points,ask,budget,adaptive,F(CFG["minimum_width"]))
        frame=pd.DataFrame(trace,columns=["resolution","sha256"])
        frame["modularity_exact"]=[exact[r] for r,_ in trace]
        save(frame,output)
        info.update(queries=len(trace),termination=why,trace_sha256=old.file_hash(output))
        old.dump(meta,info)
        print(case,method,len(trace),round(info["wall_s"],2),flush=True)
