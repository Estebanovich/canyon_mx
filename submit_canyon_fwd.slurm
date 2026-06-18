#!/bin/bash
#==============================================================================
# submit_canyon_fwd.slurm -- 16-day forward spin-up on the ENLARGED grid
# (252x288, LAT_S=30.0). nIter0=0 -> endTime 16 d; pChkptFreq=950400 writes a
# PERMANENT pickup.0000031680 (day 11) for the adjoint, plus diag_* every 3 h.
#==============================================================================
#SBATCH --job-name=canyon_fwd
#SBATCH --partition=id
#SBATCH --nodes=1
#SBATCH --ntasks=24
#SBATCH --cpus-per-task=1
#SBATCH --time=08:00:00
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
# fresh inputs + clean old output
rm -f STDOUT.* STDERR.* diag_*.data diag_*.meta pickup*.data pickup*.meta \
      monitor*.txt run_fwd.log RUN_RC_FWD 2>/dev/null
for f in $EXP/input/*; do ln -sf "$f" .; done
ln -sf $EXP/build/mitgcmuv mitgcmuv

echo ">>> canyon_fwd (enlarged) inicio: $(date)  nodo: $(hostname)  np=$NP"
time mpirun -n "$NP" ./mitgcmuv > run_fwd.log 2>&1
RC=$?; echo "exit_rc=$RC" > RUN_RC_FWD
grep -c "NORMAL END" run_fwd.log >> RUN_RC_FWD 2>/dev/null || true
if grep -q "NORMAL END" run_fwd.log 2>/dev/null; then
    echo "<<< canyon_fwd NORMAL END  fin: $(date)"
    ls -la pickup.0000031680.data pickup_ptracers.0000031680.data 2>/dev/null
else
    echo "ERROR: forward NO termino con NORMAL END"; tail -40 run_fwd.log; exit 3
fi
