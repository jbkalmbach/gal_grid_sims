#!/usr/bin/env python
"""Recover the raw atmospheric seeing (``seeingFwhm500``) for visits whose
opsim-db row has it set to NULL.

Background
----------
imSim's atmospheric PSF needs ``rawSeeing`` -- the atmosphere-only PSF FWHM in
arcsec at 500 nm and at zenith.  ``imsim/opsim_data.py`` reads it straight from
the opsim db column ``seeingFwhm500``::

    self.meta['rawSeeing'] = self.meta['seeingFwhm500']   # opsim_data.py

A handful of visits in ``dp2_visits_fixed.db`` never received the simulated-
atmosphere augmentation, so ``seeingFwhm500`` (and the other simulated-only
columns: ``fwhm_500_zenith``, ``atm_fwhm``, the Zernikes ``z4``-``z28``, ...)
are NULL.  When imSim then does ``float(None)`` the whole visit dies before any
detector renders::

    TypeError: float() argument must be a string or a real number, not 'NoneType'

The *observational* seeing columns are still populated for these visits -- in
particular ``seeingFwhmEff`` (the effective-FWHM seeing) and ``seeingFwhmGeom``.

Method
------
imSim derives ``FWHMeff`` from ``rawSeeing`` with a fixed, monotonic model
(``AtmosphericPSF.FWHMeff(rawSeeing, band, altitude)``).  Because the mapping is
monotonic we can invert it: find the ``rawSeeing`` that reproduces the visit's
stored ``seeingFwhmEff`` at its own band and altitude.  That recovers the raw
500 nm zenith seeing that is self-consistent with the metadata imSim will use
(it sets ``meta['FWHMeff'] = seeingFwhmEff`` regardless).

The script calls imSim's *own* ``FWHMeff``/``FWHMgeom`` methods (no hand-copied
constants) and cross-checks the result: the recomputed ``FWHMgeom`` should match
the db's ``seeingFwhmGeom``.  A close match means the recovered value is the
original raw seeing to within model/rounding differences.

Usage
-----
Run inside an environment where ``import imsim`` works (e.g. the DESC stack /
``run_in_desc_stack.sh`` wrapper, or ``source ~/setup_aos_dev.sh`` if imSim is
installed there)::

    python recover_seeingFwhm500.py                     # default: the 4 DM-57008 visits
    python recover_seeingFwhm500.py 2025070400440 ...   # explicit visit list
    python recover_seeingFwhm500.py --db /path/to.db 2025070400440

The recovered value is passed to imSim on the command line as::

    galsim <config>.yaml input.opsim_data.visit=<V> input.atm_psf.rawSeeing=<value> ...

so no edit of the (read-only, shared) opsim db is required and the visits whose
``seeingFwhm500`` is populated are left untouched.

If the geometry cross-check does NOT match, the db's Eff/Geom were produced with
a different model/units than imSim's; fall back to using ``dimm_seeing`` (a ~500
nm zenith seeing measurement) as the ``rawSeeing`` proxy instead.
"""

import argparse
import sqlite3

import imsim.opsim_data as opsim_data

# The opsim db that the imSim run reads (jchiang8's shared, read-only copy).
DEFAULT_DB = "/pscratch/sd/j/jchiang8/dp2_sims_dev/dp2_visits_fixed.db"

# Visits found with NULL seeingFwhm500 for the DM-57008 grid run.
DEFAULT_VISITS = [
    "2025070400440",
    "2025070400441",
    "2025070600482",
    "2025070600483",
]


def _psf_model():
    """Return a bare instance of imSim's AtmosphericPSF.

    We only need the ``FWHMeff``/``FWHMgeom`` methods, and those use nothing but
    the arguments we pass them, so we skip ``__init__`` with ``__new__`` rather
    than build a full (expensive) atmosphere.
    """
    cls = next(c for c in vars(opsim_data).values()
               if isinstance(c, type) and "FWHMeff" in c.__dict__)
    return cls.__new__(cls)


def recover_rawseeing(fwhm_eff, band, altitude, model=None):
    """Invert imSim's FWHMeff model to get rawSeeing (= seeingFwhm500).

    Parameters
    ----------
    fwhm_eff : float
        The visit's stored ``seeingFwhmEff`` (arcsec).
    band : str
        One of ``'ugrizy'``.
    altitude : float
        Telescope altitude, in whatever units imSim's model expects (same value
        imSim would read from the db ``altitude`` column).
    model : AtmosphericPSF, optional
        Reusable bare instance from :func:`_psf_model`.

    Returns
    -------
    float
        The ``rawSeeing`` whose modelled ``FWHMeff`` equals ``fwhm_eff``.
    """
    if model is None:
        model = _psf_model()
    # FWHMeff is monotonically increasing in rawSeeing -> simple bisection.
    lo, hi = 0.05, 5.0
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if model.FWHMeff(rawSeeing=mid, band=band, altitude=altitude) < fwhm_eff:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("visits", nargs="*", default=DEFAULT_VISITS,
                    help="observationId(s) to recover (default: the 4 DM-57008 visits)")
    ap.add_argument("--db", default=DEFAULT_DB, help="opsim sqlite db path")
    args = ap.parse_args()

    model = _psf_model()
    con = sqlite3.connect(args.db)
    con.row_factory = sqlite3.Row
    cols = [c[1] for c in con.execute("PRAGMA table_info(observations)")]
    altcol = next(c for c in cols if c.lower() in ("altitude", "altitude_deg", "alt"))

    print(f"{'visit':<15}{'band':<5}{'alt':>8}{'rawSeeing':>12}"
          f"{'geom_chk':>10}{'geom_db':>10}{'  match'}")
    results = {}
    for v in args.visits:
        r = con.execute("SELECT * FROM observations WHERE observationId=?",
                        (int(v),)).fetchone()
        if r is None:
            print(f"{v:<15}  NOT FOUND")
            continue
        filt = r["filter"]
        band = filt if isinstance(filt, str) else "ugrizy"[int(filt)]
        alt, eff_db, geom_db = r[altcol], r["seeingFwhmEff"], r["seeingFwhmGeom"]
        raw = recover_rawseeing(eff_db, band, alt, model=model)
        geom_chk = model.FWHMgeom(rawSeeing=raw, band=band, altitude=alt)
        ok = "ok" if abs(geom_chk - geom_db) < 0.03 * geom_db else "CHECK!"
        print(f"{v:<15}{band:<5}{alt:>8.3f}{raw:>12.4f}"
              f"{geom_chk:>10.4f}{geom_db:>10.4f}  {ok}")
        results[v] = raw
    con.close()

    if results:
        print("\n# copy-paste as per-visit galsim overrides:")
        for v, raw in results.items():
            print(f"#   input.opsim_data.visit={v} input.atm_psf.rawSeeing={raw:.4f}")

    return results


if __name__ == "__main__":
    main()
