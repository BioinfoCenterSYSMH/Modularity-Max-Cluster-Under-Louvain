#!/bin/sh
set -eu
cd /work
mkdir lib
export R_LIBS=/work/lib MAKEFLAGS=-j2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
R CMD INSTALL -l /work/lib filelock_1.0.3.tar.gz
R CMD INSTALL -l /work/lib MML_0.3.1.9077.1.tar.gz
cp /scripts/glibc_heaps.c /work/
R CMD SHLIB glibc_heaps.c
sha256sum lib/MML/libs/MML.so
Rscript --vanilla -e 'print(loadedNamespaces());stopifnot(as.character(packageVersion("MML"))=="0.3.1.9077.1");sessionInfo()'
getconf GNU_LIBC_VERSION
