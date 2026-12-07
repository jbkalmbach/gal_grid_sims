#!/bin/bash
#SBATCH --account=m1727
#SBATCH --constraint=cpu
#SBATCH --qos=regular
#SBATCH --nodes=1
#SBATCH --exclusive
#SBATCH --time=06:00:00
#SBATCH --job-name=imsim-rerun
#SBATCH --output=logs/imsim-rerun-%A_%a.out
#SBATCH --error=logs/imsim-rerun-%A_%a.err
# One exclusive node per BAD visit: 4 visits -> array 0-3.
#SBATCH --array=0-3

set -euo pipefail
exec 2>&1

# =========================================================================
# Re-run the 4 visits that failed with float(None) on seeingFwhm500.
# The opsim db (jchiang8, read-only) has NULL seeingFwhm500 for these, so we
# supply the recovered raw-500nm-zenith seeing via input.atm_psf.rawSeeing.
# Values were recovered by inverting imsim's FWHMeff() against the populated
# seeingFwhmEff column (geom cross-check matched to ~1-2%).
# =========================================================================
VISIT_IDS=(2025070400440 2025070400441 2025070600482 2025070600483)
SEEINGS=(   1.1826        1.1182        1.3658        1.4103       )

# ---- config (matches imsim_pair_node.sbatch) ----------------------------
IMSIM_YAML="/pscratch/sd/b/brycek/gal_grid_sims/imsim_inputs/imsim-grid-run-20261125.yaml"
ATM_DIR="/pscratch/sd/b/brycek/grid_galaxies/imsim_output/atm_psf_files"
WORKDIR="${WORKDIR:-$SLURM_SUBMIT_DIR}"
WRAPPER="${WRAPPER:-$WORKDIR/run_in_desc_stack.sh}"
IMAGE="${IMAGE:-lsstdesc/stack-jupyter:prod}"
NDET=189            # full focal plane: detectors 0..188
PACK=64            # concurrent single-core renders per node (~8G each -> ~512G)
# -------------------------------------------------------------------------

cd "$WORKDIR"
mkdir -p logs

# keep every packed worker single-threaded so PACK of them don't oversubscribe
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export DESCSTACKUSERBASE=/pscratch/sd/b/brycek/add_packages

VISIT_ID=${VISIT_IDS[$SLURM_ARRAY_TASK_ID]}
RAW_SEEING=${SEEINGS[$SLURM_ARRAY_TASK_ID]}

echo "[$(date -Is)] host=$(hostname) visit=${VISIT_ID} rawSeeing=${RAW_SEEING} dets=0-$((NDET-1)) pack=${PACK}"

# ---- drop any stale/corrupt per-visit atm_psf pickle so det 0 regenerates
echo "removing stale atm_psf pickle(s) for ${VISIT_ID}"
rm -f "${ATM_DIR}/atm_psf_${VISIT_ID}-"*.pkl

# ---- one-off wrapper sanity check (once per node) -----------------------
echo "---- wrapper sanity check ----"
shifter --image="${IMAGE}" "$WRAPPER" bash -c '
  command -v galsim && galsim --version
  python -c "import galsim, imsim; print(galsim.__version__, imsim.__version__)"
'

# ---- per-detector worker ------------------------------------------------
run_one() {
  local DET=$1
  local LOG="logs/imsim-${VISIT_ID}-${DET}.log"
  local rc=0
  # `|| rc=$?` keeps a galsim failure from tripping `set -e` here, so we can
  # record the real exit code and RETURN it (callers can then react to it).
  {
    echo "[$(date -Is)] host=$(hostname) visit=${VISIT_ID} det=${DET} rawSeeing=${RAW_SEEING}"
    shifter --image="${IMAGE}" "$WRAPPER" \
      galsim "${IMSIM_YAML}" \
        input.opsim_data.visit="${VISIT_ID}" \
        input.atm_psf.rawSeeing="${RAW_SEEING}" \
        stamp.rawSeeing="${RAW_SEEING}" \
        output.det_num.first="${DET}" \
        output.det_num.nitems=1 \
      || rc=$?
    echo "[$(date -Is)] visit ${VISIT_ID} det ${DET} galsim exit=${rc}"
  } > "$LOG" 2>&1
  return $rc
}
export -f run_one
export VISIT_ID RAW_SEEING IMSIM_YAML WRAPPER IMAGE

# ---- 1) detector 0 alone: builds the shared atm_psf pickle --------------
# Running it solo avoids the concurrent-write race that corrupts the pickle.
# If det 0 fails (e.g. a NULL opsim field reached via OpsimData), surface the
# error into THIS log instead of letting `set -e` kill the job silently, and
# don't fan out the rest of a visit that can't even render one detector.
echo "---- generating atm_psf pickle via detector 0 ----"
if ! run_one 0; then
  echo "[$(date -Is)] ERROR: detector 0 failed for visit ${VISIT_ID}; not fanning out." >&2
  echo "---- last 30 lines of logs/imsim-${VISIT_ID}-0.log ----" >&2
  tail -n 30 "logs/imsim-${VISIT_ID}-0.log" >&2
  exit 1
fi

# ---- 2) remaining detectors load the pickle, PACK at a time -------------
echo "---- real run: detectors 1-$((NDET-1)), ${PACK} concurrent ----"
rc=0
seq 1 $((NDET-1)) | xargs -P "$PACK" -I{} bash -c 'run_one "$@"' _ {} || rc=$?

n_done=$(ls "logs/imsim-${VISIT_ID}-"*.log 2>/dev/null | wc -l)
n_ok=$(grep -l "galsim exit=0" "logs/imsim-${VISIT_ID}-"*.log 2>/dev/null | wc -l)
echo "[$(date -Is)] visit ${VISIT_ID} done; detectors ok=${n_ok}/${n_done}; xargs rc=${rc}"
exit $rc
