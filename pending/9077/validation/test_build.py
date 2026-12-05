"""Produce a separate instrumented test library. No test override ships in MML."""
from pathlib import Path
import os,shutil,subprocess
d=Path(__file__).resolve().parent
p=d/'diagnostic-src'/'MML'
shutil.copytree(d/'MML',p)
x=p/'src/path.cpp'
s=x.read_text();pos=s.index('Rcpp::List enumerate_parallel_cpp(')
tail=s[pos:].replace('const auto starts = initial.starts();','const std::vector<Rational> starts{ resolution(Rcpp::as<std::string>(split_points[0])) };',1)
# The first split argument now *only* denotes the lower bound, including 0.
tail=tail.replace('initial_ranges(plan, split_points, limit, workers, false)','initial_ranges(plan, Rcpp::CharacterVector(0), limit, workers, false)',1)
x.write_text(s[:pos]+tail)
x=p/'src/simple_branch.h';s=x.read_text();anchor='budget / bytes));'
assert s.count(anchor)==1
x.write_text(s.replace(anchor,anchor+'\n        if (std::getenv("MML_TEST_FORCE_PREFIX")) max_pending = 0;'))
q=d/'testlib';q.mkdir()
env=dict(os.environ,PATH='C:/rtools45/x86_64-w64-mingw32.static.posix/bin;C:/rtools45/usr/bin;'+os.environ['PATH'],MAKEFLAGS='-j2',LANG='C')
with (d/'diagnostic-build.log').open('w') as f:
    subprocess.run(['C:/Program Files/R/R-4.6.0/bin/R.exe','CMD','INSTALL','--no-multiarch','--library='+str(q),str(p)],cwd=d,env=env,stdout=f,stderr=subprocess.STDOUT,check=True)
