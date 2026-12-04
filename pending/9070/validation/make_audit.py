"""Build a diagnostic source tree from the frozen MML 9062 package.
Usage: python make_audit.py path/to/9062/MML new-directory/MML
The new directory must not exist. Install its package into a separate R library.
"""
import argparse,hashlib,shutil
from pathlib import Path as P
ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('source',type=P);ap.add_argument('output',type=P);a=ap.parse_args()
s=a.source;d=a.output;here=P(__file__).resolve().parent
assert not d.exists() and 'Version: 0.3.1.9062' in (s/'DESCRIPTION').read_text()
f=s/'src/path.cpp';assert hashlib.sha256(f.read_bytes().replace(b'\r\n',b'\n')).hexdigest()=='125b8b9ea8149a78db779ee7eb8896b73a1fef14c1173ab23607d102c091eaa0'
shutil.copytree(s,d,ignore=shutil.ignore_patterns('*.dll','*.so','*.o','*.a'))
f=d/'src/path.cpp';x=f.read_text()
def sub(a,b):
 global x
 assert x.count(a)==1,a
 x=x.replace(a,b)
sub('namespace {',(here/'audit.inc').read_text()+'\nnamespace {')
sub('if (right && choices.size()','if(ob70)ob70->a.push_back(target);\n        if (right && choices.size()')
sub('            cache.collect(g,','            auto au_start=auclock();\n            cache.collect(g,')
sub('            for (int target : targets) {','            if(ob70)ob70->cost.push_back(double(auclock()-au_start));\n            for (int target : targets) {')
sub('    } while (changed);','        if(ob70)ob70->rounds.push_back(ob70->a.size());\n    } while (changed);')
sub('        Labels group = move_units(*current, trace);','        Labels group = move_units(*current, trace); if(ob70)ob70->levels.push_back(ob70->a.size());')
f.write_text(x+'\n'+(here/'audit_end.inc').read_text()+'\n')
f=d/'src/RcppExports.cpp';x=f.read_text();key='static const R_CallMethodDef CallEntries[] = {';assert x.count(key)==1
f.write_text(x.replace(key,'RcppExport SEXP mml_reference_trace(SEXP,SEXP,SEXP);\n'+key+'\n    {"mml_reference_trace", (DL_FUNC) &mml_reference_trace, 3},'))
