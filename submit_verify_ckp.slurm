#!/bin/bash
#==============================================================================
# submit_verify_ckp.slurm -- grdchk verification of the Tapenade BINOMIAL-CKP
# (binomial checkpointing) adjoint. Runs grdchk twice from a cold start (nIter0=0):
#   (1) nTimeSteps=10  : NSNAPS(50) > nsteps -> store-all, regression vs C-2.
#   (2) nTimeSteps=120 : NSNAPS(50) < nsteps -> revolve RECOMPUTES (the new path).
# grdchk self-validates: adjoint gradient vs finite-difference, per control element.
#==============================================================================
#SBATCH --job-name=canyon_vckp
#SBATCH --partition=id
#SBATCH --nodes=1
#SBATCH --ntasks=24
#SBATCH --cpus-per-task=1
#SBATCH --time=00:40:00
#SBATCH --output=/LUSTRE/HOME/esteban/MITgcm/verification/canyon_mx/run_verify/slurm_%x_%j.log
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=estebanci@atmosfera.unam.mx

set -eo pipefail
EXP=/LUSTRE/HOME/esteban/MITgcm/verification/canyon_mx
RUN=$EXP/run_verify
NP=${SLURM_NTASKS:-24}

set +e; source /LUSTRE/HOME/esteban/MITgcm/setup_env.sh; set -e
ulimit -s unlimited || true
cd "$RUN"

run_one () {
  local tag=$1 dataf=$2
  echo ">>> grdchk $tag  ($(date))"
  cp "$EXP/verify_ckp/$dataf" data
  rm -f STDOUT.* STDERR.* costfunction* adxx_* tapStack* 2>/dev/null
  time mpirun -n "$NP" ./mitgcmuv_tap_adj > run_${tag}.log 2>&1 || true
  mkdir -p out_${tag}
  cp STDOUT.0000 out_${tag}/ 2>/dev/null || true
  echo "--- $tag grad-check lines ---"
  grep -E "grad-res|ADM  |adm |gfd|grad" STDOUT.0000 2>/dev/null | tail -30
  echo "--- $tag NORMAL END? ---"; grep -c "NORMAL END" STDOUT.0000 2>/dev/null || echo 0
}

run_one nt10  data.nt10
run_one nt120 data.nt120
echo "<<< verify done $(date)"
