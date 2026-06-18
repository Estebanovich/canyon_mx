#!/bin/bash
#==============================================================================
# submit_canyon_restart.slurm
# Reanuda la corrida forward de canyon_mx (Fase 4: ptracers + Nr=56 + diffKr 3D
# + viento ERA5) desde el checkpoint rolling ckptA (timeStep 31680 = dia 11),
# tras un SIGKILL externo en ts ~33150 al correr en el nodo interactivo.
#
#   - restart:  nIter0=31680, startTime=950400 -> endTime=1382400 (dia 16)
#               lee pickup.0000031680 + pickup_ptracers.0000031680
#   - corre en la particion 'id' (nodo dedicado de 24 cores) para no volver
#     a ser matado por el reaper del nodo compartido 'ometeotl'.
#
# Ejecutable ya compilado en build/mitgcmuv (MPI, SIZE.h 6x4 = 24 ranks).
# Envio:  sbatch submit_canyon_restart.slurm
#==============================================================================
#SBATCH --job-name=canyon_restart
# NB: corre en la particion 'id' (nodos Haswell E5-2670v3, SIN AVX512). El
# ejecutable DEBE estar compilado con el optfile _avx2 (PROCF=-xCORE-AVX2
# -axCORE-AVX512, binario fat) o falla con "illegal instruction (AVX512)".
# La particion 'interactivo' (ometeotl, AVX512) NO esta permitida para la cuenta.
#SBATCH --partition=id
#SBATCH --nodes=1
#SBATCH --ntasks=24                # = nPx*nPy de SIZE.h (6x4)
#SBATCH --cpus-per-task=1
#SBATCH --time=08:00:00
#SBATCH --output=/LUSTRE/HOME/esteban/MITgcm/verification/canyon_mx/run/slurm_%x_%j.log
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=estebanci@atmosfera.unam.mx

set -eo pipefail

EXP=/LUSTRE/HOME/esteban/MITgcm/verification/canyon_mx
RUN=$EXP/run
NP=${SLURM_NTASKS:-24}

# --- Entorno Intel (relajado: los vars.sh de Intel no son nounset-clean) -----
set +e
source /LUSTRE/HOME/esteban/MITgcm/setup_env.sh
set -e
ulimit -n 6000 || true

EXE=$EXP/build/mitgcmuv
[[ -x "$EXE" ]] || { echo "ERROR: falta el ejecutable $EXE"; exit 1; }

cd "$RUN"
# enlazar el ejecutable (run/mitgcmuv suele ser ya un symlink -> build/mitgcmuv)
ln -sf "$EXE" mitgcmuv

# usar el namelist de restart (data en run/ es symlink -> reemplazar por copia real)
rm -f data
cp -f "$EXP/input/data.restart" data

# verificar que estan los pickups del restart
for f in pickup.0000031680.data pickup_ptracers.0000031680.data; do
    [[ -f "$f" ]] || { echo "ERROR: falta pickup $f"; exit 2; }
done

echo ">>> canyon_mx restart desde ts 31680  inicio: $(date)  nodo: $(hostname)"
time mpirun -n "$NP" ./mitgcmuv > run_part2.log 2>&1
RC=$?
echo "exit_rc=$RC" > RUN_RC2
grep -c "ended Normally" STDOUT.0000 >> RUN_RC2 2>/dev/null || true

if grep -q "NORMAL END" STDOUT.0000 2>/dev/null || grep -q "ended Normally" STDOUT.0000 2>/dev/null; then
    echo "<<< canyon_mx restart: NORMAL END  fin: $(date)"
else
    echo "ERROR: restart NO termino con NORMAL END"; tail -40 run_part2.log; exit 3
fi
