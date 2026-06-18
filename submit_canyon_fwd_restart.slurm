#!/bin/bash
#==============================================================================
# submit_canyon_fwd_restart.slurm -- RESTART forward from rolling checkpoint
# ckptA (step 25920, day 9.0). Continues to endTime (step 46080, day 16),
# writing PERMANENT pickup.0000031680 (day 11) for the adjoint along the way.
# Does NOT delete pickup.ckpt* (the restart source). data has nIter0=25920,
# pickupSuffix='ckptA'.
#==============================================================================
#SBATCH --job-name=canyon_fwd
#SBATCH --partition=id
#SBATCH --nodes=1
#SBATCH --ntasks=24
#SBATCH --cpus-per-task=1
#SBATCH --time=14:00:00
#SBATCH --output=/LUSTRE/HOME/esteban/MITgcm/verification/canyon_mx/run/slurm_%x_%j.log
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=estebanci@atmosfera.unam.mx

set -eo pipefail
EXP=/LUSTRE/HOME/esteban/MITgcm/verification/canyon_mx
RUN=$EXP/run
NP=${SLURM_NTASKS:-24}
set +e; source /LUSTRE/HOME/esteban/MITgcm/setup_env.sh; set -e
ulimit -s unlimited || true

cd "$RUN"
# Preserve the 0-9 day log + checkpoints; clean only stale monitor/RC.
[ -f STDOUT.0000 ] && [ ! -f STDOUT.0000.day0-9 ] && cp -f STDOUT.0000 STDOUT.0000.day0-9 2>/dev/null || true
rm -f monitor*.txt run_fwd.log RUN_RC_FWD 2>/dev/null
# Relink inputs (brings in edited data: nIter0=25920, pickupSuffix='ckptA').
# pickup.ckptA.* live in RUN already -- do NOT delete them.
for f in $EXP/input/*; do ln -sf "$f" .; done
ln -sf $EXP/build/mitgcmuv mitgcmuv

echo ">>> canyon_fwd RESTART from ckptA (step 25920): $(date)  nodo: $(hostname)  np=$NP"
ls -la pickup.ckptA.data pickup_ptracers.ckptA.data
time mpirun -n "$NP" ./mitgcmuv > run_fwd.log 2>&1
RC=$?; echo "exit_rc=$RC" > RUN_RC_FWD
grep -c "NORMAL END" run_fwd.log >> RUN_RC_FWD 2>/dev/null || true
if grep -q "NORMAL END" run_fwd.log 2>/dev/null; then
    echo "<<< canyon_fwd NORMAL END  fin: $(date)"
    ls -la pickup.0000031680.data pickup_ptracers.0000031680.data 2>/dev/null
else
    echo "ERROR: forward restart NO termino con NORMAL END"; tail -40 run_fwd.log; exit 3
fi
