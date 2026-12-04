#!/bin/bash
#SBATCH --account=m1727
#SBATCH --constraint=cpu
#SBATCH --qos=regular
#SBATCH --nodes=1
#SBATCH --exclusive
#SBATCH --time=02:00:00
#SBATCH --job-name=imsim-pregen
#SBATCH --output=logs/pregen-%A.out
#SBATCH --error=logs/pregen-%A.err

# Pre-generate the per-visit atmospheric-PSF pickle for every visit BEFORE the
# parallel render array runs (imsim_pair_node.sbatch).
#
# Why this exists
# ---------------
# imSim's atm_psf input writes a single shared pickle per visit
# (atm_psf_<visit>-<snap>-<band>.pkl).  Each detector is a separate `galsim`
# process, and imSim does a non-atomic "if not exists: build; write" at startup.
# When many detectors of the same visit start together and the pickle is not yet
# there, they ALL build and write the same path at once -> a truncated/null file
# -> `_pickle.UnpicklingError: invalid load key, '\x00'` and lost detectors.
# (Detectors of one visit also straddle nodes, so a per-node fix is not enough.)
#
# Running exactly ONE writer per visit here removes the race: afterwards every
# detector process in the array only READS the pickle (concurrent reads are
# safe).  Submit this first and make the array depend on it with
# `--dependency=afterok:<jobid>` (submit_imsim_node.sh does this automatically).
#
# Required env (exported by submit_imsim_node.sh, or set by hand):
#   VISITS       comma-separated visit ids
# Optional env:
#   IMSIM_YAML, ATM_DIR, WRAPPER, IMAGE, PREGEN_DET (default 0), PACK (default 60)

set -euo pipefail
exec 2>&1

: "${VISITS:?VISITS must be set (comma-separated visit ids)}"

IMSIM_YAML="${IMSIM_YAML:-/pscratch/sd/b/brycek/gal_grid_sims/imsim_inputs/imsim-grid-run-20261125.yaml}"
ATM_DIR="${ATM_DIR:-/pscratch/sd/b/brycek/grid_galaxies/imsim_output/atm_psf_files}"
WORKDIR="${WORKDIR:-$SLURM_SUBMIT_DIR}"
WRAPPER="${WRAPPER:-$WORKDIR/run_in_desc_stack.sh}"
IMAGE="${IMAGE:-lsstdesc/stack-jupyter:prod}"
PREGEN_DET="${PREGEN_DET:-0}"   # one detector is enough to build+save the pickle
PACK="${PACK:-60}"              # distinct visits -> distinct files, so safe to parallelize

cd "$WORKDIR"
mkdir -p logs

export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export DESCSTACKUSERBASE=/pscratch/sd/b/brycek/add_packages

IFS=',' read -r -a VIS_ARR <<< "$VISITS"
echo "[$(date -Is)] pregen atm_psf: ${#VIS_ARR[@]} visits, det=${PREGEN_DET}, pack=${PACK}"

# ---- one writer per visit (builds that visit's pickle) ------------------
pregen_one() {
  local VISIT_ID=$1
  local LOG="logs/pregen-${VISIT_ID}.log"
  {
    echo "[$(date -Is)] host=$(hostname) visit=${VISIT_ID} building atm_psf pickle"
    # Drop any stale/corrupt pickle(s) for this visit so this single writer
    # regenerates a clean one (glob covers whatever snap/band it used).
    rm -f "${ATM_DIR}/atm_psf_${VISIT_ID}-"*.pkl
    # Rendering one detector triggers imSim's input setup, which builds and
    # saves the pickle.  noclobber=True keeps it from rewriting that detector's
    # eimage if it already exists; the pickle is still built either way.
    shifter --image="${IMAGE}" "$WRAPPER" \
      galsim "${IMSIM_YAML}" \
        input.opsim_data.visit="${VISIT_ID}" \
        output.det_num.first="${PREGEN_DET}" \
        output.det_num.nitems=1 \
        output.noclobber=True
    echo "[$(date -Is)] visit ${VISIT_ID} pregen exit=$?"
  } > "$LOG" 2>&1
}
export -f pregen_one
export ATM_DIR IMSIM_YAML WRAPPER IMAGE PREGEN_DET

rc=0
printf '%s\n' "${VIS_ARR[@]}" \
  | xargs -P "$PACK" -I{} bash -c 'pregen_one "$@"' _ {} \
  || rc=$?

# Verify every visit now has a loadable pickle; fail the job (so the dependent
# array does NOT start) if any are missing, rather than racing again downstream.
missing=0
for v in "${VIS_ARR[@]}"; do
  if ! ls "${ATM_DIR}/atm_psf_${v}-"*.pkl >/dev/null 2>&1; then
    echo "MISSING atm_psf pickle for visit ${v} (see logs/pregen-${v}.log)" >&2
    missing=$((missing + 1))
  fi
done

echo "[$(date -Is)] pregen done; xargs rc=${rc}; missing=${missing}"
(( missing == 0 && rc == 0 )) || exit 1
