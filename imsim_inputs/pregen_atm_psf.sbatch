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
# process doing a non-atomic "if not exists: build; write" at startup, so when
# many detectors of one visit start together with no pickle yet, they ALL build
# and write the same path at once -> a truncated/null file ->
# `_pickle.UnpicklingError: invalid load key, '\x00'`.  (Detectors of one visit
# also straddle nodes, so a per-node fix is not enough.)
#
# Running exactly ONE writer per visit here removes the race: afterwards every
# detector in the array only READS the pickle (concurrent reads are safe).
#
# This version is safe to point at the FULL visit list:
#   * a visit whose pickle already loads cleanly is SKIPPED (no rebuild);
#   * a missing/corrupt pickle is rebuilt by this single writer;
#   * a visit that cannot build only because seeingFwhm500 is NULL is REPORTED
#     and allowed through -- its array tasks crash in input-parsing before any
#     pickle is written, so they fail cleanly without racing (rerun those via
#     rerun_bad_visits.sbatch with input.atm_psf.rawSeeing);
#   * any OTHER missing pickle is treated as an unexpected failure and makes
#     this job exit non-zero, so the afterok-dependent array does NOT start.
#
# Required env (exported by submit_imsim_node.sh, or set by hand):
#   VISITS       comma-separated visit ids
# Optional env:
#   IMSIM_YAML, ATM_DIR, WRAPPER, IMAGE, OPSIM_DB, PREGEN_DET (0), PACK (60)

set -uo pipefail
exec 2>&1

: "${VISITS:?VISITS must be set (comma-separated visit ids)}"

IMSIM_YAML="${IMSIM_YAML:-/pscratch/sd/b/brycek/gal_grid_sims/imsim_inputs/imsim-grid-run-20261125.yaml}"
ATM_DIR="${ATM_DIR:-/pscratch/sd/b/brycek/grid_galaxies/imsim_output/atm_psf_files}"
OPSIM_DB="${OPSIM_DB:-/pscratch/sd/j/jchiang8/dp2_sims_dev/dp2_visits_fixed.db}"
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

# ---- one writer per visit: skip if valid, else (re)build ----------------
# Leaves a per-visit marker: logs/pregen-<visit>.ok  (valid pickle present)
#                        or  logs/pregen-<visit>.fail (no valid pickle)
pregen_one() {
  local VISIT_ID=$1
  local LOG="logs/pregen-${VISIT_ID}.log"
  rm -f "logs/pregen-${VISIT_ID}.ok" "logs/pregen-${VISIT_ID}.fail"
  {
    local pkl rc
    # (1) skip if an existing pickle loads cleanly
    pkl=$(ls "${ATM_DIR}/atm_psf_${VISIT_ID}-"*.pkl 2>/dev/null | head -1 || true)
    if [[ -n "$pkl" ]] && shifter --image="${IMAGE}" "$WRAPPER" \
         python -c 'import pickle,sys; pickle.load(open(sys.argv[1],"rb"))' "$pkl" \
         >/dev/null 2>&1; then
      echo "[$(date -Is)] visit ${VISIT_ID} existing pickle OK ($pkl) -> skip build"
      : > "logs/pregen-${VISIT_ID}.ok"
      exit 0
    fi
    # (2) drop any stale/corrupt pickle, then build a clean one (single writer)
    echo "[$(date -Is)] visit ${VISIT_ID} building atm_psf pickle"
    rm -f "${ATM_DIR}/atm_psf_${VISIT_ID}-"*.pkl
    shifter --image="${IMAGE}" "$WRAPPER" \
      galsim "${IMSIM_YAML}" \
        input.opsim_data.visit="${VISIT_ID}" \
        output.det_num.first="${PREGEN_DET}" \
        output.det_num.nitems=1 \
        output.noclobber=True
    rc=$?
    echo "[$(date -Is)] visit ${VISIT_ID} pregen galsim exit=${rc}"
    # galsim exit 0 => input setup succeeded => pickle built+saved.
    if (( rc == 0 )); then
      : > "logs/pregen-${VISIT_ID}.ok"
    else
      : > "logs/pregen-${VISIT_ID}.fail"
    fi
  } > "$LOG" 2>&1
}
export -f pregen_one
export ATM_DIR IMSIM_YAML WRAPPER IMAGE PREGEN_DET

printf '%s\n' "${VIS_ARR[@]}" \
  | xargs -P "$PACK" -I{} bash -c 'pregen_one "$@"' _ {}

# ---- gate: classify visits that still lack a valid pickle ---------------
nopkl=()
for v in "${VIS_ARR[@]}"; do
  [[ -f "logs/pregen-${v}.ok" ]] || nopkl+=("$v")
done

ok_count=$(( ${#VIS_ARR[@]} - ${#nopkl[@]} ))
echo "[$(date -Is)] pregen: ${ok_count}/${#VIS_ARR[@]} visits have a valid pickle"

if (( ${#nopkl[@]} == 0 )); then
  echo "[$(date -Is)] pregen done: all pickles present."
  exit 0
fi

# Which of the no-pickle visits are expected (seeingFwhm500 IS NULL)?  These
# fail cleanly in the array (crash in input-parsing before any pickle write),
# so they do not cause a race and must not block the other visits.
null_csv=$(IFS=,; echo "${nopkl[*]}")
mapfile -t expected < <(
  python3 - "$OPSIM_DB" "$null_csv" <<'PY'
import sqlite3, sys
db, visits = sys.argv[1], [v for v in sys.argv[2].split(",") if v]
try:
    con = sqlite3.connect(db)
    for v in visits:
        row = con.execute(
            "SELECT seeingFwhm500 FROM observations WHERE observationId=?",
            (int(v),)).fetchone()
        if row is not None and row[0] is None:   # row found, value NULL
            print(v)
except Exception as e:                            # if the db can't be read,
    sys.stderr.write(f"null-seeing check failed: {e!r}\n")  # treat none as expected
PY
)

# unexpected = nopkl - expected
unexpected=()
for v in "${nopkl[@]}"; do
  hit=0
  for e in "${expected[@]}"; do [[ "$v" == "$e" ]] && { hit=1; break; }; done
  (( hit )) || unexpected+=("$v")
done

if (( ${#expected[@]} )); then
  echo "[$(date -Is)] NULL-seeing visits (expected; rerun via rerun_bad_visits.sbatch): ${expected[*]}"
fi

if (( ${#unexpected[@]} )); then
  echo "[$(date -Is)] UNEXPECTED pregen failures (no valid pickle, seeing not NULL): ${unexpected[*]}" >&2
  echo "  -> blocking the render array; inspect logs/pregen-<visit>.log for these." >&2
  exit 1
fi

echo "[$(date -Is)] pregen done: all remaining gaps are expected NULL-seeing visits; array may proceed."
exit 0
