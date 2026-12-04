from pathlib import Path
import sys,itertools,random
sys.path.insert(0,str(Path(__file__).resolve().parent/'MML/inst/engineering'))
from mml_progress import snapshot,F,join,intersect,diff,decode,forecast,render
def ev(k,r=0,c=0,l='-',h='-',lc=1,rc=0,x=0,tid=1):return (100,[str(v) for v in [k,r,c,l,h,lc,rc,x,tid]])
meta=dict(cells=100,start_ms=0,workers=4,version='9076',domain='Inf',cap='Inf')
plan=[ev('plan',l='Inf',h='2',x=2),ev('root',1,l=0,h='Inf')]
def snap(z):return snapshot(meta,plan+z,100)
z=[ev('leaf',1,1,0,1),ev('leaf',1,1,1,2,0,1),ev('direct',1,2,0,2,1,1)]
s=snap(z);assert s['coverage_fraction']=='1' and s['missing_points']==['1'] and not s['all_points_solved'] and not s['job_complete']
s=snap(z+[ev('leaf',1,1,1,1,1,1,tid=2)]);assert s['all_points_solved'] and s['global_certified_singleton_coordinates']==1 and s['roots_done']==0
assert snap(z[:2])['coverage_fraction']=='0'
assert snap([ev('working',1,1,0,2,1,1),ev('known',1,2,0,2,1,1)])['coverage_fraction']=='0'
assert snap([ev('certified',0,0,0,'Inf')])['all_points_solved']
assert snapshot(meta,[ev('plan',l='0',h='2',x=1),ev('direct',1,1,0,0,1,1)],100)['coverage_fraction']=='1'
assert snap([ev('rootcpu',1,x=1000000000),ev('park',1,1,0,1,x=17),ev('claim',1,1,x=17,tid=2)])['roots'][1]['parked_children']==0
for seed in range(100):
 rng=random.Random(seed)
 def gen():return join([tuple(sorted([(F(rng.randrange(6)),rng.randrange(2)) for _ in range(2)])) for j in range(4)])
 a,b=gen(),gen()
 for pt in itertools.product(map(F,range(6)),range(2)):
  at=lambda s:any(l<=pt<h for l,h in s)
  assert at(intersect(a,b))==(at(a) and at(b));assert at(diff(a,b))==(at(a) and not at(b))
assert list(decode(['@\t1\n','root\t1\t0\t0\t2\t1\t1\t0\t1']))==[]
assert forecast(meta,snap([]),[]) is None
print('PASS exact interval algebra, orphan point, analytic cut, component intersection, donation, partial writes, refusal')
