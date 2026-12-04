from pathlib import Path
import sys,json
d=Path(__file__).resolve().parent;sys.path.insert(0,str(d/'MML/inst/engineering'));from mml_progress import *
out=d/'backtest';out.mkdir(exist_ok=True);checks=[]
for p in [*sorted((d/'heldout').glob('*')),*sorted((d/'edge-runs').glob('*'))]:
 if not p.is_dir():continue
 meta,ev,_,end=readrun(p)
 if end is None:assert p.name=='failed';continue
 final=snapshot(meta,ev,end,end)
 assert final['job_complete'] and final['all_points_solved']
 assert all(k['parked_children']==0 for k in final['roots'].values())
 # Independently reconstruct from leaf certificates, unit-wise analytic
 # solutions and cap/tail theorems, with all root-completion events omitted.
 no_roots=snapshot(meta,[(t,f) for t,f in ev if f[0]!='closed'],end)
 assert no_roots['all_points_solved'] and not no_roots['job_complete'],p
 carry={};ix=0
 for frac in [.1,.2,.4,.6,.8,1]:
  now=meta['start_ms']+(end-meta['start_ms'])*frac
  j=ix
  while j<len(ev) and ev[j][0]<=now:j+=1
  inc=snapshot(meta,ev[ix:j],now,end,carry);wh=snapshot(meta,ev[:j],now,end)
  assert inc==wh,(p,frac,[k for k in inc if inc[k]!=wh[k]]);ix=j
  if p.name=='fibro-4-2' and frac==.4:
   hs=json.loads((out/'history.json').read_text());wh['progress_estimate']=forecast(meta,wh,allowed_history(meta,hs,'fibro'))
   (out/'example-coverage.html').write_text(render(wh),encoding='utf8');(out/'example-snapshot.json').write_text(json.dumps(wh,indent=2))
 checks.append(dict(case=p.name,roots=final['roots_total'],leaves=final['leaves'],points=final['observed_singleton_coordinates'],file_bytes=(p/'coverage.tsv').stat().st_size))
(out/'integration.json').write_text(json.dumps(checks,indent=2));print(len(checks),'complete journals verified')
