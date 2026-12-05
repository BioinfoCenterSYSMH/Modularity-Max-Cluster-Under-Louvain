#!/bin/sh
set -eu
cd /work
export R_LIBS=/work/lib OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MML_OPTIONAL_MEMORY_MIB=2048 MML_PREFIX_DONATION=1
MML_EXPECTED_DLL_SHA256=$(sha256sum /work/lib/MML/libs/MML.so | cut -d' ' -f1);export MML_EXPECTED_DLL_SHA256
for cap in 2 12; do
  for MML_VALIDATION_WORKERS in 1 10; do
    export MML_VALIDATION_WORKERS
    sh /scripts/run-glibc.sh "$cap" Rscript --vanilla /scripts/verify_1k.R candidate /work/lib MML 0.3.1.9077.1 "/work/results/qa-$cap-$MML_VALIDATION_WORKERS" /work/qa-inputs/beta13.rds
  done
done
