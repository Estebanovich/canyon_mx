#!/bin/bash
#==============================================================================
# submit_canyon_adjoint.slurm  -- Phase-5 Stage C-3 PRODUCTION adjoint run.
# Tapenade adjoint of canyon_mx (hydrostatic, no KPP, OBCS+ERA5-wind forward
# forcing, ptracers). Computes d(omega)/d(controls) where omega = event-window
# (days 12.5-15.5) TIME-MEAN up-canyon deep tracer transport on the geomorphometric
# curtain, and the controls are initial T (xx_theta), vertical diffusivity
# (xx_diffkr) and wind stress (xx_fu/xx_fv). Writes adxx_* sensitivity maps.
#
#   - forward sweep: day 11 (ts 31680) -> day 15.5 (ts 44640), reads the day-11
#     pickup (pickup{,_ptracers}.0000031680, NH pickup read with
#     pickupStrictlyMatch=.FALSE.); reverse sweep -> adxx_theta/diffkr/fu/fv.
#   - partition 'id' (Haswell, NO AVX512): EXE MUST be the _avx2 build.
#
#   sbatch submit_canyon_adjoint.slurm
#==============================================================================
#SBATCH --job-name=canyon_adj
#SBATCH --partition=id
#SBATCH --nodes=1
#SBATCH --ntasks=24                # = nPx*nPy of code_ad/SIZE.h (6x4)
#SBATCH --cpus-per-task=1
#SBATCH --time=18:00:00          # binomial-ckp reverse recomputes ~3-4x forward
#SBATCH --output=/LUSTRE/HOME/esteban/MITgcm/verification/canyon_mx/run_ad/slurm_%x_%j.log
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=estebanci@atmosfera.unam.mx

set -eo pipefail

EXP=/LUSTRE/HOME/esteban/MITgcm/verification/canyon_mx
RUN=$EXP/run_ad
NP=${SLURM_NTASKS:-24}

set +e
source /LUSTRE/HOME/esteban/MITgcm/setup_env.sh
set -e
ulimit -n 6000 || true
ulimit -s unlimited || true

EXE=$EXP/build_ad/mitgcmuv_tap_adj
[[ -x "$EXE" ]] || { echo "ERROR: falta el adjunto $EXE"; exit 1; }

cd "$RUN"
ln -sf ../input_ad/* .
ln -sf "$EXE" mitgcmuv_tap_adj
# day-11 pickup from the forward run (read at nIter0=31680)
ln -sf ../run/pickup.0000031680.data .
ln -sf ../run/pickup.0000031680.meta .
ln -sf ../run/pickup_ptracers.0000031680.data .
ln -sf ../run/pickup_ptracers.0000031680.meta .
for f in pickup.0000031680.data pickup_ptracers.0000031680.data; do
    [[ -e "$f" ]] || { echo "ERROR: falta pickup $f"; exit 2; }
done
rm -f RUN_RC_ADJ adxx_*.data adxx_*.meta costfunction.* STDOUT.* STDERR.*

echo ">>> canyon_mx ADJOINT (C-3) inicio: $(date)  nodo: $(hostname)  np=$NP"
time mpirun -n "$NP" ./mitgcmuv_tap_adj > run_adj.log 2>&1
RC=$?
echo "exit_rc=$RC" > RUN_RC_ADJ
# NOTE: in the Tapenade adjoint build "NORMAL END" is emitted to stdout
# (-> run_adj.log, 1 per rank) and NOT to the per-rank STDOUT.0000. Check
# run_adj.log, else a successful run is misreported as FAILED.
grep -c "NORMAL END" run_adj.log >> RUN_RC_ADJ 2>/dev/null || true

if grep -q "NORMAL END" run_adj.log 2>/dev/null; then
    echo "<<< canyon_mx ADJOINT: NORMAL END  fin: $(date)"
    echo "    cost (global fc):"; grep "global fc" STDOUT.0000 | tail -1
    ls -la adxx_theta.0000000000.data adxx_diffkr.0000000000.data adxx_fu.0000000000.data 2>/dev/null
else
    echo "ERROR: adjoint NO termino con NORMAL END"; tail -50 run_adj.log; exit 3
fi
