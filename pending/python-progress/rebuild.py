"""Build the Simple MML shared library in this checkout with GNU C++17 and system Boost."""
from pathlib import Path
import os,shutil,subprocess

def build():
    root=Path(__file__).resolve().parent
    compiler=os.environ.get("CXX","g++")
    cc=shutil.which(compiler)
    if cc is None:
        raise SystemExit("Install a GNU C++17 compiler and place g++ on PATH, or set CXX to its path.")
    # A compiler with native unsigned __int128 and POSIX threads is required.
    flags=["-std=gnu++17","-O2","-DNDEBUG","-DBOOST_ALL_NO_LIB","-pthread","-shared",
           "-I.","-Ivendor"]
    inc=os.environ.get("MML_BOOST_INCLUDE")
    if inc:
        flags.append("-I"+str(Path(inc).resolve()))
    if os.name=="nt":
        flags+=["-static","-s","-Wl,--no-insert-timestamp","-mfpmath=sse","-msse2"]
        output="mml9044.dll"
    else:
        flags+=["-fPIC","-fvisibility=hidden"]
        output="libmml9044.so"
    env=dict(os.environ,PATH=str(Path(cc).parent)+os.pathsep+os.environ.get("PATH",""))
    subprocess.run([cc,*flags,"bridge.cpp","-o",output],cwd=root,env=env,check=True)
    return root/output

if __name__=="__main__":
    print(build())
