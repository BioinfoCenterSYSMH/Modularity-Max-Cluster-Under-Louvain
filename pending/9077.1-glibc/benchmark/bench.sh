#!/bin/sh
set -eu
cd /work
export R_LIBS=/work/lib OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MML_OPTIONAL_MEMORY_MIB=2048 MML_PREFIX_DONATION=1
mkdir results
getconf GNU_LIBC_VERSION >results/host.txt
grep -E '^Cpus_allowed_list|^Mems_allowed_list' /proc/self/status >>results/host.txt
sha256sum /graph/triangle.rds /work/lib/MML/libs/MML.so >>results/host.txt
for ix in 17 379; do
   MALLOC_ARENA_MAX=2 Rscript --vanilla /scripts/trial.R "$ix" "serial-$ix" reference
   n=0
   for k in 2 12 12 2; do
      n=$((n+1))
      MALLOC_ARENA_MAX="$k" Rscript --vanilla /scripts/trial.R "$ix" "tile-$ix-$n-$k" trial
   done
done
