from pathlib import Path
import os,shutil,subprocess as sp
d=Path(__file__).resolve().parent;out=d/'decomposition';out.mkdir();src=out/'MML'
shutil.copytree(d/'profile/MML',src,ignore=shutil.ignore_patterns('*.o','*.dll','*.so'))
def mod(f,a,b):
 p=src/'src'/f;s=p.read_text();assert s.count(a)==1,(f,a);p.write_text(s.replace(a,b))
mod('path.cpp','uint64_t count[8]{},timed[8]{},ns[8]{}','uint64_t count[12]{},timed[12]{},ns[12]{}')
mod('simple_branch.h','    BranchState(const BranchState& s)\n','    BranchState(const BranchState& s):BranchState(s,Costs::Meter(&cost,6)){}\n    BranchState(const BranchState& s,const Costs::Meter&)\n')
mod('simple_branch.h','++cost.replays;State resumed(s);','++cost.replays;State resumed=[&]{Costs::Meter m(&cost,7);return State(s);}();')
mod('shared_scan.h','    score_branch_partitions(out.result, *input.root, total);','    {Costs::Meter m(&cost,8);score_branch_partitions(out.result,*input.root,total);}')
mod('structural.h','    return compose(paths, upper, include_upper);','    Costs::Meter m(&cost,9);return compose(paths,upper,include_upper);')
mod('path.cpp','    Rcpp::List result = to_r(path, total, n);\n    result["search_plan"] = meta;', '''    auto before=std::chrono::steady_clock::now();
    Rcpp::List result=[&]{Costs::Meter m(&cost,10);return to_r(path,total,n);}();
    result["costs"]=Rcpp::List::create(Rcpp::_["calls"]=Rcpp::NumericVector(cost.count,cost.count+12),Rcpp::_["samples"]=Rcpp::NumericVector(cost.timed,cost.timed+12),Rcpp::_["ns"]=Rcpp::NumericVector(cost.ns,cost.ns+12),Rcpp::_["edges"]=double(cost.edges),Rcpp::_["graph_s"]=FixedPrefixObserver::seconds(fixed_observer.entry,fixed_observer.graph),Rcpp::_["plan_s"]=FixedPrefixObserver::seconds(fixed_observer.graph,fixed_observer.plan),Rcpp::_["scan_and_meta_s"]=FixedPrefixObserver::seconds(fixed_observer.plan,before));
    result["search_plan"] = meta;''')
env=dict(os.environ,PATH='C:/rtools45/x86_64-w64-mingw32.static.posix/bin;C:/rtools45/usr/bin;'+os.environ['PATH'],MAKEFLAGS='-j2',MML_PREFIX_LEAVES='0',MML_OPTIONAL_MEMORY_MIB='2048')
lib=out/'lib';lib.mkdir()
with (out/'build.log').open('w') as f:sp.run(['C:/Program Files/R/R-4.6.0/bin/x64/Rcmd.exe','INSTALL','--no-multiarch','--library='+str(lib),src],check=True,env=env,stdout=f,stderr=sp.STDOUT)
s=(d/'window.R').read_text().replace('certificate=v','certificate=v, costs=x$costs');(out/'window.R').write_text(s)
import json
for win in ['hot','mid','high']:
 ref=json.loads(next((d/'validation/windows').glob(win+'*A.json')).read_text())
 for mode in '01':
  p=out/(win+mode+'.json')
  with p.with_suffix('.log').open('w') as f:sp.run(['C:/Program Files/R/R-4.6.0/bin/x64/Rscript.exe','--vanilla',out/'window.R',lib,p,os.environ['MML_TRIANGLE'],*ref['domain']],env=env|dict(MML_TERMINAL_CUT=mode),stdout=f,stderr=sp.STDOUT,check=True)
  assert json.loads(p.read_bytes())['hash']==ref['hash']
