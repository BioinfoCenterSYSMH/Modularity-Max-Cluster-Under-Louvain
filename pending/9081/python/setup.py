"""Build the platform-specific numerical worker. Python and the worker share no ABI."""
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import sys

from setuptools import Distribution, setup
from setuptools.command.build_py import build_py
from setuptools.command.bdist_wheel import bdist_wheel

ROOT = Path(__file__).parent.resolve()


class PlatformDistribution(Distribution):
    def has_ext_modules(self):
        return True


class BuildWorker(build_py):
    def run(self):
        super().run()
        dest = Path(self.build_lib).resolve() / "mml_clustering"
        dest.mkdir(parents=True,exist_ok=True)
        target = dest / ("mml-worker.exe" if os.name=="nt" else "mml-worker")
        configured = os.environ.get("CXX")
        if configured and Path(configured).is_file():
            cxx = [configured]
        elif configured:
            cxx = shlex.split(configured)
        else:
            cxx = [shutil.which("c++") or shutil.which("g++") or ("cl" if os.name=="nt" else "c++")]
        sources = [str(ROOT/"native"/(s+".cpp")) for s in ("worker","path","seurat_path","jaccard_projection")]
        boost = os.environ.get("BOOST_INCLUDEDIR")
        if Path(cxx[-1]).stem.lower()=="cl":
            flags = ["/std:c++17","/EHsc","/O2","/MT","/bigobj","/utf-8","/DBOOST_ALL_NO_LIB"]
            if boost:
                flags.append("/I"+boost)
            cmd = cxx + flags + sources + ["/Fe:"+str(target)]
        else:
            flags = ["-std=c++17","-O2","-pthread","-DBOOST_ALL_NO_LIB"]
            if boost:
                flags.extend(["-I",boost])
            if os.name=="nt":
                flags.extend(["-static","-s","-Wl,--no-insert-timestamp"])
            elif sys.platform.startswith("linux"):
                flags.extend(["-static-libstdc++","-static-libgcc"])
            cmd = cxx + flags + sources + ["-o",str(target)]
        temporary = Path(self.get_finalized_command("build").build_temp).resolve()
        temporary.mkdir(parents=True,exist_ok=True)
        subprocess.run(cmd,cwd=temporary,check=True)


class PlatformWheel(bdist_wheel):
    def get_tag(self):
        _,_,platform = super().get_tag()
        return "py3","none",platform


setup(distclass=PlatformDistribution,cmdclass={"build_py":BuildWorker,"bdist_wheel":PlatformWheel})
