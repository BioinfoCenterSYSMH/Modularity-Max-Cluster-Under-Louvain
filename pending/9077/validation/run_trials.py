from pathlib import Path
import json,subprocess,os,time,psutil,hashlib,sys
d=Path(__file__).resolve().parent
graph=d.parent/'MML_focus_20261202/ablation/graph-input/triangle.rds'
base=d.parent/'MML_9058_two_rounds_20261204/r2/verified/lib'
r='C:/Program Files/R/R-4.6.0/bin/x64/Rscript.exe'
scene=json.loads((d/'fork_scene.json').read_bytes())
lo,hi=(scene['probe_window'][i] for i in ('lower','upper'))
out=d/'results';out.mkdir(exist_ok=True)
def run(key,win,lo,hi,mode,force=False,parallel=4):
    log=out/(key+'.log'); report=out/(key+'.json')
    assert not report.exists()
    workers=1 if mode=='serial' else parallel
    env=dict(os.environ,LANG='C',OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',
             MML_PREFIX_DONATION='0' if mode=='off' else '1')
    env.pop('MML_TEST_FORCE_PREFIX',None);env.pop('MML_ENGINEERING_DIR',None)
    if force:env['MML_TEST_FORCE_PREFIX']='1'
    lib=base if mode=='serial' else d/'testlib'
    with log.open('w') as f:
        proc=psutil.Popen([r,'--vanilla',str(d/'trial.R'),str(lib),str(graph),lo,hi,mode,str(workers),str(out/(win+'.rds')),str(report)],stdout=f,stderr=subprocess.STDOUT,env=env)
        peak=0
        while proc.poll() is None:
            try:
                info=proc.memory_info();peak=max(peak,getattr(info,'peak_wset',info.rss))
            except psutil.NoSuchProcess:break
            time.sleep(.12)
    if proc.wait():raise RuntimeError(log.read_text(errors='replace'))
    rec=json.loads(report.read_bytes());rec['peak_working_set_bytes']=peak
    report.write_text(json.dumps(rec,indent=2)+'\n')
    print(key,'elapsed',rec['elapsed'],'CPU',rec['cpu'],'partitions',rec['partitions'],'scheduler',rec['scheduler'],flush=True)
if __name__=='__main__':
    if sys.argv[1]=='reference':run('reference','scene',lo,hi,'serial')
    elif sys.argv[1]=='ten':
        assert (d/'verified/VERIFIED.json').exists()
        for i,mode in enumerate(('off','on','on','off')):
            run(f'ten-{i+1}-{mode}','scene',lo,hi,mode,True,10)
    else:
        assert (d/'verified/VERIFIED.json').exists()
        for force,tag in [(False,'natural'),(True,'prefix')]:
            for i,mode in enumerate(('off','on','on','off')):
                run(f'{tag}-{i+1}-{mode}','scene',lo,hi,mode,force)
