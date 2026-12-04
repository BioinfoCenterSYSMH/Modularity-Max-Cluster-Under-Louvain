"""Diagnostic instrumentation only. Pay the same parent setup for both arms.
Stop at coverage of the frozen rightmost point, even if a leaf spans past it."""
from pathlib import Path
import os,shutil,subprocess as sp
d=Path(__file__).resolve().parent;v=d/'profile';v.mkdir(exist_ok=True);src=v/'MML'
shutil.copytree(d/'MML',src)
def sub(f,a,b):
 p=src/'src'/f;s=p.read_text();assert s.count(a)==1,(f,a);p.write_text(s.replace(a,b))
code=(d/'prefix_observer.inc').read_text()
code=code.replace('if (prefix_leaves == static_cast<uint64_t>(stop))', '''static const Rational end(std::getenv("MML_HOT_END"));
          if (upper=="Inf" || Rational(upper)>end || (Rational(upper)==end && right))''')
sub('path.cpp','#include "flat_graph.h"', '''#include "flat_graph.h"
struct Costs{
  uint64_t count[8]{},timed[8]{},ns[8]{},edges=0,copies=0,replays=0;
  struct Meter {int slot;Costs* c;bool sample;std::chrono::steady_clock::time_point t;
   Meter(Costs* parent,int i):slot(i),c(parent),sample((++c->count[i]%(i<3?127:1))==0){
    if(sample){++c->timed[i];t=std::chrono::steady_clock::now();}}
   ~Meter(){if(sample)c->ns[slot]+=std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::steady_clock::now()-t).count();}};
};
thread_local Costs cost;
'''+code)
sub('path.cpp','    auto start = resolution(lower);','    fixed_observer.reset();auto start = resolution(lower);')
sub('path.cpp','    auto path = plan.scan(start, limit, include_upper);','''    fixed_observer.plan=FixedPrefixObserver::clock::now();
    IntervalData path;try{path=plan.scan(start,limit,include_upper);}catch(FixedPrefixStop&){
      Rcpp::List z=fixed_observer.report(true);
      z["calls"]=Rcpp::NumericVector(cost.count,cost.count+8);z["samples"]=Rcpp::NumericVector(cost.timed,cost.timed+8);z["ns"]=Rcpp::NumericVector(cost.ns,cost.ns+8);z["edges"]=double(cost.edges);z["copies"]=double(cost.copies);z["resumes"]=double(cost.replays);
      return z;
    }''')
sub('path.cpp','    auto graph = build_graph(n, i, j, type, values, overlap, k, total);\n    mml_eng::position(0,0);','    auto graph = build_graph(n, i, j, type, values, overlap, k, total); fixed_observer.graph=FixedPrefixObserver::clock::now();\n    mml_eng::position(0,0);') if False else None
p=src/'src/path.cpp';s=p.read_text();ix=s.index('    fixed_observer.reset();');s=s[:ix]+s[ix:].replace('    mml_eng::position(0,0);','    fixed_observer.graph=FixedPrefixObserver::clock::now();mml_eng::position(0,0);',1);p.write_text(s)
sub('simple_reuse.h','        Row& row = rows[u];\n        targets.clear();','        Costs::Meter meter(&cost,0); Row& row = rows[u];\n        targets.clear();')
sub('simple_reuse.h','            auto accumulate = [&](int v, const auto& weight) {','            auto accumulate = [&](int v, const auto& weight) {++cost.edges;')
sub('paired_rows.h','    const W& degree = s.level->degree[u];\n    s.volume[source] -= degree;','    Costs::Meter meter(&cost,1);const W& degree = s.level->degree[u];\n    s.volume[source] -= degree;')
sub('simple_branch.h','    void apply(int winner) {','    void apply(int winner) {Costs::Meter meter(&cost,2);')
sub('simple_branch.h','        auto next = level->contracted(group, ids, count, cache);','        auto next = [&]{Costs::Meter meter(&cost,3);return level->contracted(group, ids, count, cache);}();')
sub('simple_branch.h','        auto id = out.ids.try_emplace(membership, static_cast<int>(out.ids.size()) + 1);','        auto id = [&]{Costs::Meter m(&cost,4);return out.ids.try_emplace(membership,static_cast<int>(out.ids.size())+1);}();')
sub('simple_branch.h','        append(result.segments, id.first->second, low, high, lc, rc);','        append(result.segments, id.first->second, low, high, lc, rc);fixed_observer.emit(membership,low,high,lc,rc,walk!=BranchWalk::ordinary);')
sub('simple_branch.h','        : level(s.level), labels(s.labels), group(s.group),','        : level((++cost.copies,s.level)), labels(s.labels), group(s.group),')
sub('simple_branch.h','                        State resumed(s);','                        ++cost.replays;State resumed(s);')
sub('simple_branch.h','            auto pieces = branch_envelope(s, scratch, range, total, ends.first, ends.last);','            auto pieces = [&]{Costs::Meter m(&cost,5);return branch_envelope(s,scratch,range,total,ends.first,ends.last);}();')
env=dict(os.environ,PATH='C:/rtools45/x86_64-w64-mingw32.static.posix/bin;C:/rtools45/usr/bin;'+os.environ['PATH'],MAKEFLAGS='-j2');lib=v/'lib';lib.mkdir()
with (v/'build.log').open('w') as f:sp.run(['C:/Program Files/R/R-4.6.0/bin/x64/Rcmd.exe','INSTALL','--no-multiarch','--library='+str(lib),src],check=True,env=env,stdout=f,stderr=sp.STDOUT)
hi=os.environ['MML_HOT_END']
for i,mode in enumerate('0110'):
 env.update(MML_TERMINAL_CUT=mode,MML_HOT_END=hi,MML_PREFIX_LEAVES='192',MML_OPTIONAL_MEMORY_MIB='2048')
 with (v/f'trial{i}.log').open('w') as f:sp.run(['C:/Program Files/R/R-4.6.0/bin/x64/Rscript.exe','--vanilla',d/'hot.R',lib,v/f'trial{i}.json',hi,os.environ['MML_TRIANGLE'],os.environ['MML_PREFIX_REFERENCE']],check=True,env=env,stdout=f,stderr=sp.STDOUT)
