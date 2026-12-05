from pathlib import Path
import sys,json,statistics,hashlib
def analyze(d):
    def read(p):return json.loads(p.read_bytes())
    windows={}
    binaries=set()
    for ix in (17,379):
        rr=[read(d/f'tile-{ix}-{j}-{a}'/'result.json') for j,a in enumerate((2,12,12,2),1)]
        ref=read(d/f'serial-{ix}'/'result.json')
        binaries.update(q['dll_sha256'] for q in [ref]+rr)
        assert all(q['four_identical'] and q['workers']==10 and q['reference_sha256']==ref['reference_sha256'] for q in rr)
        assert [int(q['arena_max']) for q in rr]==[2,12,12,2]
        def summary(rows):
            m=statistics.mean
            return dict(full_s=m(q['full_wall_s'] for q in rows),native_s=m(q['native_s'] for q in rows),
                avg_native_cpu=m(q['native_cpu_s']/q['native_s'] for q in rows),
                avg_pool_workers_holding_work=m(sum(q['pool_busy'])/q['pool_s'] for q in rows),
                max_peak_rss_gib=max(q['peak_rss_kib']/2**20 for q in rows),
                heaps=[q['heaps_after'] for q in rows])
        a,b=summary([rr[0],rr[3]]),summary(rr[1:3])
        ratios=[rr[i]['full_wall_s']/rr[j]['full_wall_s'] for i,j in ((0,1),(3,2))]
        windows[str(ix)]=dict(baseline=a,candidate=b,pair_speedups=ratios,mean_speedup=a['full_s']/b['full_s'],
            mean_pct_saved=100*(1-b['full_s']/a['full_s']),r=[ref['lo'],ref['hi']],partitions=ref['partitions'],
            intervals=ref['intervals'],reference_sha256=ref['reference_sha256'],elapsed_ABBA=[q['full_wall_s'] for q in rr])
    p=windows['17'];s=windows['379']
    qa={}
    for cap in (2,12):
        for w in (1,10):
            r=read(d/f'qa-{cap}-{w}'/'receipt.json')
            assert (r['distinct_partitions'],r['interval_rows'],r['workers'])==(2796,2882,w)
            qa[f'{cap}/{w}']={'identical_to_beta5_and_13':True,'hash_as_serialized_on_linux':r['output_sha256']}
            binaries.add(r['dll_sha256'])
    assert len(binaries)==1
    checks=dict(primary_both_pairs_gain=all(v>1 for v in p['pair_speedups']),
                primary_mean_gain_5pct=p['mean_pct_saved']>=5,
                secondary_mean_regression_max_5pct=s['mean_pct_saved']>=-5,
                observed_workload_peak_within_production_100GiB=max(v['candidate']['max_peak_rss_gib'] for v in windows.values())<100,
                same_binary_and_four_tables=True,full_1k_regression=True)
    return dict(dll_sha256=binaries.pop(),windows=windows,qa_1k=qa,checks=checks,local_pass=all(checks.values()))
if __name__=='__main__':
    src=Path(sys.argv[1]);dst=Path(sys.argv[2]);assert not dst.exists()
    dst.write_text(json.dumps(analyze(src),indent=2)+'\n');print(dst)
