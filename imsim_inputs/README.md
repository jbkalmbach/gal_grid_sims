# Running imSim at NERSC on a generated grid skyCatalog

These files run imSim on a skyCatalog produced by `run_grid_skycatalog.py` or
`dp2_footprint_skycatalog.py`, pulling visit info from a DP2 opsim database.

## Files
- `imsim-grid-run.yaml` — imSim config (galsim CLI). Based on the DP2 dev base
  config, with `input.sky_catalog.obj_types: [galaxy, star]` (the grid galaxies
  plus the sparse irregular stars our generators add for calibration) and the
  catalog path pointing at a generated `skyCatalog.yaml`.
- `opsim_visits.py` — browse the opsim `observations` table to pick a visit
  (`observationId`) by field / band / RA-Dec / night.
- `fix_seqnum.py` — post-process raw outputs to correct the `SEQNUM`/`OBSID`
  headers (see step 4).
- `pregen_atm_psf.sbatch` — single-writer pre-build of each visit's atm_psf
  pickle before a parallel render (see "Atmospheric PSF files" below).
- `rerun_bad_visits.sbatch` — rerun visits whose `seeingFwhm500` is NULL,
  supplying a recovered `input.atm_psf.rawSeeing`.
- `recover_seeingFwhm500.py` — recover the raw 500 nm seeing for NULL-
  `seeingFwhm500` visits by inverting imSim's `FWHMeff()`.
- `make_rerun_csv.py` — build a rerun visit CSV (short/failed visits) from an
  ingest log such as `nohup.out`.

## 1. Pick a visit from the DP2 opsim db
```bash
python opsim_visits.py --db /pscratch/sd/j/jchiang8/dp2_sims_dev/dp2_visits_fixed.db \
    --target Rubin_SV_320_-15 --band r --limit 20
# or a cone search:
python opsim_visits.py --db .../dp2_visits_fixed.db --ra 320 --dec -15 --radius 3 --band r
```
Note the `observationId` you want.

## 2. Generate the skyCatalog covering that field (example: 68-tract field)
```bash
python ../dp2_footprint_skycatalog.py \
    --tracts-file ../footprints/dp2_tracts_Rubin_SV_320_-15.txt \
    --spacing 20 --mag "norm:loc=20,scale=0.5" --hlr 0.5 --seed 42 \
    --star-density 0.15 --star-mag-min 18 --star-mag-max 21 \
    --star-exclusion-arcsec 5 --star-seed 7 \
    --out-dir $SCRATCH/grid_catalogs --name dp2_sv320
```
This writes `$SCRATCH/grid_catalogs/dp2_sv320/skyCatalog.yaml` (+ parquet for
both the `galaxy` and `star` object types). Stars are on by default at
`--star-density 0.15` stars/arcmin² (a couple dozen per detector); pass
`--star-density 0` for a galaxy-only catalog. Star magnitudes are drawn
uniformly across `--star-mag-min`..`--star-mag-max` (default 18–21): bright
stars anchor the astrometric fit and give PSF selection high-S/N candidates,
while the faint end fills out the number density. Set the two equal for a single
fixed magnitude, or pass `--star-mag <float|scipy-spec>` to override the range.
Star positions are uniform-random (aperiodic, so `matchPessimisticB` finds a
unique pattern) but `--star-exclusion-arcsec` (default 5″) rejects any star
landing within that radius of a grid galaxy, keeping stars isolated. Keep that
radius well below half `--spacing` or the only room left is the hex-cell
centers — a regular dual lattice that re-breaks astrometry. The irregular stars
are required for `calibrateImage` (PSF + astrometry) to run — see
`../refcat_prep/README.md`.

Because a star's brightness is baked into the catalog's `lsst_flux_<band>`
columns, changing the magnitude range means **regenerating the catalog, re-running
imSim, and rebuilding the refcat** — the matcher needs bright *measured* sources
in the images, not just in the reference catalog.

## 3. Run imSim (one CCD; det 94 = R22_S11)
```bash
galsim imsim-grid-run.yaml \
    input.sky_catalog.file_name=$SCRATCH/grid_catalogs/dp2_sv320/skyCatalog.yaml \
    input.opsim_data.file_name=/pscratch/sd/j/jchiang8/dp2_sims_dev/dp2_visits_fixed.db \
    input.opsim_data.visit=<observationId>
```
Output goes to `output/<visit>/` (eimage + amp files + truth catalog), per the
`output.dir` template in the YAML.

## 4. Fix the SEQNUM/OBSID headers before ingest
imSim recomputes the daily sequence number by counting exposures earlier in the
`day_obs` (`imsim/opsim_data.py`) instead of using the opsim db's own `seq_num`
column.  For the DP2 `*_fixed` dbs the stored `seq_num` already decomposes the
`observationId` exactly (`observationId = day_obs * 1e5 + seq_num`), so the
recounted value is wrong and the ingested raws get the wrong `exposure` id
(e.g. visit `2025060400350` ingests as `seq_num` 105 instead of 350).

`fix_seqnum.py` repairs already-generated raws in place, deriving the correct
value from the headers (`RUNNUM - DAYOBS * 100000`) and rewriting both `SEQNUM`
and `OBSID`:
```bash
# dry run first — report changes without writing
python fix_seqnum.py --dry-run \
    $SCRATCH/grid_galaxies/imsim_output/run_dp2_footprint_grid_mag_22/

# then fix in place
python fix_seqnum.py \
    $SCRATCH/grid_galaxies/imsim_output/run_dp2_footprint_grid_mag_22/
```
It accepts files, globs, or directories (walked recursively).  Run it **before**
ingesting the raws — the butler bakes the `exposure` id in at ingest time, so
raws already ingested with the wrong `seq_num` must be re-ingested after fixing.
Assumes single-snap visits (true for DP2).

## Batch submission at scale (shared vs. exclusive nodes)
Two submit scripts fan a `(visit, detector)` sweep out over Slurm; both take the
same `--visits-csv`/`--visit-ids`, `--first-n`, `--dets`, `--exclude-dets`, and
`--dry-run` flags and export the visit/detector lists to their `.sbatch`.

- `submit_imsim.sh` → `imsim_pair_array.sbatch`: **shared** QoS. One array
  element per pair, each 1 core / 8 GB, `--throttle N` concurrent (default 80).
  Good for small sweeps and incremental fill-in — you only pay for the cores you
  use.
- `submit_imsim_node.sh` → `imsim_pair_node.sbatch`: **exclusive** `regular`-QoS
  nodes (node-packing). Each array element is one whole Perlmutter CPU node
  (128 cores / 512 GB) that runs `--pack` pairs at a time (default 60,
  memory-safe at ~8 GB each) across successive waves. Choose the split either
  way: `--nodes N` asks for exactly N nodes (chunk derived as
  `ceil(pairs/N)`), or `--waves W` sets `chunk = pack*W` per node and lets the
  node count fall out as `ceil(pairs/chunk)` (`--nodes` wins if both given).
  Too few nodes to finish within the 48 h wall limit prints a warning with the
  minimum node count that fits.
  `--node-throttle N` caps concurrent nodes; `--time` is computed from the wave
  count (`waves*1h50m + buffer`, capped at the 48 h `regular` max — see
  <https://docs.nersc.gov/jobs/policy/>) and is overridable via a trailing
  `-- --time=HH:MM:SS`. Faster for large sweeps
  (guaranteed whole nodes instead of waiting for shared slots), at the cost of
  whole-node charging. Per-pair logs land in `logs/imsim-<visit>-<det>.log`.
  Before the render array it auto-submits `pregen_atm_psf.sbatch` and chains the
  array to it with `--dependency=afterok`, and the array renders with
  `output.noclobber=True` so a relaunch only fills missing detectors. Use
  `--no-pregen` to skip the pre-build or `--pregen-only` to run just it (see
  "Atmospheric PSF files").

```bash
# preview node count / chunk / time without submitting
./submit_imsim_node.sh --visits-csv visits.csv --dets 90-98 --exclude-dets 94 \
    --pack 60 --waves 4 --dry-run

# submit for real
./submit_imsim_node.sh --visits-csv visits.csv --dets 90-98 --exclude-dets 94
```

## Atmospheric PSF files (`atm_psf_files/`)
imSim caches each visit's atmospheric phase screens in one shared pickle,
`atm_psf_<visit>-<snap>-<band>.pkl`, at the path set by
`input.atm_psf.save_file` in the YAML. The first `galsim` process for a visit
builds it (seconds–minutes); every later detector of that visit just loads it.

**Concurrency hazard.** Each detector is a separate `galsim` process, and imSim
does a *non-atomic* "if the file is missing, build it and write it" at startup.
When many detectors of the same visit start together with no pickle yet, they
all build and write the same path at once, leaving a truncated/zero-filled file.
Subsequent loads then die with:
```
_pickle.UnpicklingError: invalid load key, '\x00'.
```
and that visit loses the affected detectors. Detectors of one visit also
straddle nodes under `submit_imsim_node.sh`, so serializing within a node is not
enough.

**Mitigation (automatic).** `submit_imsim_node.sh` submits
`pregen_atm_psf.sbatch` first — a single-writer pass that creates each visit's
pickle exactly once — and holds the render array with
`--dependency=afterok:<pregen_jobid>`, so the parallel array only ever *reads*
the pickle. The array also runs with `output.noclobber=True`, so a relaunch
fills only missing detectors and never rewrites a pickle. Pregen is safe to
point at the full visit list; per visit it:
- skips one whose pickle already loads cleanly,
- deletes and rebuilds a missing/corrupt one,
- reports (but does not block on) one that can't build only because
  `seeingFwhm500` is NULL — those fail cleanly downstream (see below),
- fails the job (holding the array) on any *other* missing pickle, so a real
  build problem is surfaced instead of racing.

No imSim patch is involved — this is entirely in the sbatch files.

**NULL `seeingFwhm500` visits.** A few DP2 visits never received the simulated-
atmosphere augmentation, so `seeingFwhm500` (imSim's `rawSeeing`) is NULL and
imSim raises `float() argument must be ... not 'NoneType'` before rendering any
detector — i.e. the whole visit is absent from the output/ingest log.
`recover_seeingFwhm500.py` recovers a self-consistent raw seeing for them by
inverting imSim's `FWHMeff()` against the populated `seeingFwhmEff` column (it
cross-checks the result against `seeingFwhmGeom`). `rerun_bad_visits.sbatch`
(one node per visit) then reruns them with `input.atm_psf.rawSeeing=<recovered>`
— no opsim-db edit, and the other visits are untouched:
```bash
# recover the values (prints a table + ready-to-paste overrides)
python recover_seeingFwhm500.py            # the known NULL visits
# rerun them (values are baked into the sbatch)
sbatch rerun_bad_visits.sbatch
```
To build the rerun list of short/failed visits from an ingest log:
```bash
python make_rerun_csv.py nohup.out -o rerun_visits.csv
```

## Notes
- The visit's band must be one for which the catalog has `lsst_flux_<band>`
  (our generators write all ugrizy for both galaxies and stars, so any band
  works).
- Stars render as point sources (`galsim.DeltaFunction`) with a flat SED; their
  total per-band flux comes from `lsst_flux_<band>` just like the galaxies, so
  the reference-catalog magnitudes round-trip exactly (see `../refcat_prep/`).
- Stars require `SIMS_SED_LIBRARY_DIR` to be set in the run environment:
  skyCatalogs' `StarObject` resolves its SED as
  `$SIMS_SED_LIBRARY_DIR/flatSED/sed_flat.txt.gz`, and if the var is unset
  `os.path.join(None, ...)` raises `TypeError`. `run_in_desc_stack.sh` sets it to
  the NERSC `sims_sed_library`. Galaxies use an inline tophat SED and never
  needed it, so galaxy-only runs worked without it.
- The catalog's tracts should overlap the visit's pointing, or the CCD will be
  empty. Match the field you chose in step 1 to the tracts in step 2.
- For a full focal plane: set `input.sky_catalog.full_focal_plane: True`,
  enable `output.off_detector_photons`, and raise `output.nfiles`/`output.nproc`.
- `input.atm_psf.save_file` caches each visit's atmospheric screens under
  `atm_psf_files/` — see "Atmospheric PSF files" above for the concurrent-write
  hazard and how `pregen_atm_psf.sbatch` + `output.noclobber` avoid it.
