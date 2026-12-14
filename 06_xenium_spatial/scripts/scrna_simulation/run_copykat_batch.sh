#!/bin/bash
# real CopyKAT on all 20 patients (panel, xenium, xenium10) + full for 5 small patients; then evaluation
set -u
umask 077
W=/lscratch/$SLURM_JOB_ID/scsim; O=.../projects/breast_sc_models/navin_scrna_downsample
PY=.../conda/envs/c2l/bin/python
cd $W
ORDER="P87 P12 P54 P88 P23 P64 P10 P28 P31 P40 P27 P99 P81 P4 P49 P47 P35 P53 P93 P69"
FULL="P93 P69 P53 P35 P47"
for p in $ORDER; do
  c=panel,xenium,xenium10; [[ " $FULL " == *" $p "* ]] && c=full,$c
  [ -f ck/$p/meta.parquet ] && [ -d ck/$p/xenium10 ] && { [[ $c != full* ]] || [ -d ck/$p/full ]; } || echo "$p $c"
done | xargs -P 4 -L 1 sh -c 'OMP_NUM_THREADS=1 '$PY' -I '$O'/scsim.py export $0 $1'
source /etc/profile.d/modules.sh; module load R/4.5 >/dev/null 2>&1
for p in $ORDER; do for c in full panel xenium10 xenium; do d=ck/$p/$c; [ -d $d ] || continue
  [ -f $d/cna_dim.txt ] || [ -f $d/ERROR.txt ] || echo $d; done; done \
 | xargs -P 4 -I{} sh -c 'R_LIBS_USER=.../projects/breast_sc_models/Rlib OMP_NUM_THREADS=1 /usr/bin/time -v Rscript '$O'/scripts/copykat_real.R {} 3 > {}/run.log 2>&1; echo "R done {} $(grep -h "copykat time" {}/run.log) $(cat {}/ERROR.txt 2>/dev/null)"'
OMP_NUM_THREADS=2 NUMBA_CACHE_DIR=$W/numba $PY -I $O/scsim.py evalck 6 $ORDER > ck/evalck.log 2>&1
echo "ALL DONE"
