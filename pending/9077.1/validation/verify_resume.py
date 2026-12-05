from pathlib import Path
import json,os,subprocess as sp,sys,time,hashlib
d=Path(__file__).resolve().parent;root=d.parent
R='C:/Program Files/R/R-4.6.0/bin/x64/Rscript.exe'
v=d/'verified'/'VERIFIED.json'
env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',LANG='C',LC_ALL='C',MML_PREFIX_DONATION='1')
if not v.exists():raise RuntimeError('Wait for public regression first')
(d/'test').mkdir(exist_ok=True)
for name,cmd in [
    ('restart',[sys.executable,str(d/'restart_test.py')]),
    ('seams',[R,'--vanilla',str(d/'checkpoint_seams.R')]),
    ('isolated',[R,'--vanilla',str(d/'isolated.R')]),
    ('edges',[R,'--vanilla',str(d/'edge_tests.R')])]:
    with (d/'test'/('qa-'+name+'.log')).open('x') as f:
        sp.run(cmd,cwd=root,env=env,stdout=f,stderr=sp.STDOUT,check=True)
    print('PASS',name,flush=True)
def read(n):return json.loads((d/'test'/n).read_bytes())
e=read('edges.json')
assert e['Ozel_44256_complete_window'] and e['partitions']==6
for mode in ('kill','graceful'):
    a=read(mode+'.json')
    assert a['committed_before_restart']>=1 and a['old_receipts_unchanged'] and a['partitions']==2796 and a['intervals']==2882
    assert a['output_sha256']==json.loads(v.read_bytes())['worker_checks']['1']['output_sha256']
t=dict(package='0.3.1.9077.1',archive_sha256=json.loads(v.read_bytes())['build']['source_sha256'],
       hard_kill=read('kill.json'),graceful_pause=read('graceful.json'),
       exact_seams=read('checkpoint_seams.json'),isolated_tests=len(read('isolated.json')['individual_verified']),
       small_cases=e['small'],Ozel_cells=44256,Ozel_partitions=e['partitions'],Ozel_intervals=e['intervals'],
       Ozel_window='[350,350.02]',Ozel_resume_workers=[1,4],Ozel_four_tables_verified=True)
(d/'LOCAL-ACCEPTED.json').write_text(json.dumps(t,indent=2)+'\n')
