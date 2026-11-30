#!/bin/bash -l
# Validation runs on Helios (Cyfronet). The package and its virtual
# environment live in $SCRATCH, not in $HOME: $HOME has a quota of 100 000
# files, and sbatch refuses jobs while $HOME is above 90% of it. Once, on the
# login node, from the package directory in $SCRATCH:
#   module -q load GCCcore/13.3.0 Python/3.12.3
#   python -m venv $SCRATCH/venvs/mcmaster-epg
#   source $SCRATCH/venvs/mcmaster-epg/bin/activate
#   pip install --no-cache-dir ".[test,validation]"
# Then:  sbatch validation/helios.sbatch
# VALIDATIONS chooses the scripts (default: validation, calibration, herd; also
# fitsummary = validation/literature/check_fit_summary.py, literature =
# validation/literature/run_literature_validation.py, herddata =
# validation/literature/run_herd_data_validation.py, protocol =
# validation/run_protocol_validation.py), for example:
#   sbatch --export=ALL,VALIDATIONS="calibration herd" validation/helios.sbatch
# SIM_SCALE (default 4 here) multiplies the numbers of simulated studies and
# herds. Helios gives every job a whole node (192 cores) and bills it as such;
# the calibration and herd scripts use all of them (SLURM_CPUS_PER_TASK), with
# one BLAS thread per process.
#SBATCH --job-name=mcmaster-epg-validation
#SBATCH --account=plgsoa27eupahw-cpu
#SBATCH --partition=plgrid
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=192
#SBATCH --time=03:00:00
#SBATCH --output=validation/helios-%j.log

set -euo pipefail
cd "$SLURM_SUBMIT_DIR"

VALIDATIONS="${VALIDATIONS:-validation calibration herd}"
scripts=()
for v in $VALIDATIONS; do
    case "$v" in
        validation)  scripts+=(validation/run_validation.py) ;;
        calibration) scripts+=(validation/run_calibration_validation.py) ;;
        herd)        scripts+=(validation/run_herd_validation.py) ;;
        fitsummary)  scripts+=(validation/literature/check_fit_summary.py) ;;
        literature)  scripts+=(validation/literature/run_literature_validation.py) ;;
        herddata)    scripts+=(validation/literature/run_herd_data_validation.py) ;;
        protocol)    scripts+=(validation/run_protocol_validation.py) ;;
        *) echo "unknown validation '$v' (choose from: validation calibration herd fitsummary literature herddata protocol)" >&2
           exit 2 ;;
    esac
done
if [ "${#scripts[@]}" -eq 0 ]; then
    echo "no validation chosen (VALIDATIONS='$VALIDATIONS')" >&2
    exit 2
fi

module -q load GCCcore/13.3.0 Python/3.12.3
source "$SCRATCH/venvs/mcmaster-epg/bin/activate"
export SIM_SCALE=${SIM_SCALE:-4}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
echo "validations: $VALIDATIONS; SIM_SCALE=$SIM_SCALE; ${SLURM_CPUS_PER_TASK:-?} CPUs on $(hostname)"
for s in "${scripts[@]}"; do
    echo "== $s, started $(date '+%F %T')"
    python "$s"
done
echo "== all done $(date '+%F %T')"
