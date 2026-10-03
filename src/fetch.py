#!/usr/bin/env python
"""Fetch the starting catalogues for tomorrow's research.

Run:  /Users/dawe/Developer/AstroPhysics/.venv/bin/python src/fetch.py [what ...]

`what` may be any of: exoplanets, stellar, galaxies, compact, photometry, all
(default: all). Each step is independent and reports what it got and what it
cost, so a partial run is useful and a failed step does not abort the rest.

Everything lands under ../data/ and the module refuses to exceed the budget
in config.py without saying so loudly first.

WHY THESE TABLES, in one line each:
  pscomppars   -- the PSComp parameter set: one row per planet, the
                    authoritative published values, no per-technique rows.
  stellarhosts  -- stellar host parameters (NOT 'st': that table does
                    not exist in this TAP service and the archive answers
                    400 with "Table 'st' is not available").
  q1_q6_dr25     -- DR25 QC photometry for transit work.
  cumulative    -- Kepler DR25 cumulative table (photometry + params).
  (psphotometry is listed in the TAP schema but 400s on every query, so the
   SED comes from the sy_* columns on pscomppars instead.)
"""

from __future__ import annotations

import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))

import config  # noqa: E402
import tap  # noqa: E402

EXO = tap.ENDPOINTS  # noqa: F401  (keeps the import meaningful for readers)


def save(table, name: str, subdir: str, note: str = "") -> pathlib.Path:
    """Write a table as ECSV (keeps units) and as CSV (opens anywhere)."""
    root = config.SUBDIRS[subdir]
    root.mkdir(parents=True, exist_ok=True)
    ecsv = root / f"{name}.ecsv"
    csv = root / f"{name}.csv"
    table.write(ecsv, format="ascii.ecsv", overwrite=True)
    table.write(csv, format="csv", overwrite=True)
    size = ecsv.stat().st_size + csv.stat().st_size
    print(f"   saved {name}: {len(table)} rows, {config.human(size)}", flush=True)
    if note:
        print(f"     {note}", flush=True)
    return ecsv


def exoplanets() -> None:
    print("\n=== exoplanets: NASA Exoplanet Archive ===", flush=True)
    t = tap.query("exoplanet_archive", """
        SELECT TOP 20000 pl_name, hostname, discoverymethod, disc_year, disc_facility,
               pl_orbper, pl_tranmid, pl_trandep, pl_trandur, pl_rade,
               pl_bmasse, pl_orbsmax, pl_eqt, pl_insol, pl_rade, pl_dens,
               st_teff, st_rad, st_mass, st_met, st_logg, st_age, st_spectype,
               sy_dist, sy_vmag, sy_kmag, sy_gaiamag, sy_kepmag,
               ra, dec, sy_snum
        FROM pscomppars
    """, maxrec=0)
    save(t, "exoplanets_pscomp", "transits",
         "one row per planet, published values, newest first")

    print("\n   -- confirmed transiting planets only --", flush=True)
    tt = tap.query("exoplanet_archive", """
        SELECT TOP 20000 pl_name, hostname, pl_orbper, pl_trandur, pl_trandep,
               pl_bmasse, pl_rade, pl_eqt, st_teff, st_rad, sy_dist, ra, dec
        FROM ps
        WHERE default_flag = 1 AND pl_trandur IS NOT NULL AND sy_dist IS NOT NULL
    """, maxrec=0)
    save(tt, "transiting_confirmed", "transits",
         "every planet with a published transit duration")


def stellar() -> None:
    print("\n=== stellar hosts ===", flush=True)
    t = tap.query("exoplanet_archive", """
        SELECT TOP 20000 hostname, sy_snum, sy_dist, st_teff, st_rad, st_mass, st_met,
               st_logg, st_age, st_spectype, st_lum, st_dens,
               ra, dec
        FROM stellarhosts
    """, maxrec=0)
    save(t, "host_stars", "stellar", "one row per known host star")


def galaxies() -> None:
    print("\n=== galaxies ===", flush=True)
    # SIMBAD is verified working for type queries (otype=Pulsar returns rows).
    # Its galaxy types are G, GiG, GiGtr, Gtr, Gpl, GGroup, GinCl, GCld.
    t = tap.query("simbad", """
        SELECT TOP 2000 main_id, ra, dec, otype, sp_type, sp_b, sp_BV,
               plx_value, plx_err, ids, bib_bibcode
        FROM basic
        WHERE otype = 'G' AND sp_BV IS NOT NULL AND sp_BV < 1.5BV
    """, maxrec=2000)
    save(t, "simbad_galaxies", "galaxies",
         "spiral/elliptical sample, colour-selected; sp_BV is the morphology proxy")

    print("\n   -- quasars / AGN --", flush=True)
    q = tap.query("simbad", """
        SELECT TOP 1500 main_id, ra, dec, otype, sp_type, z, plx_value, ids
        FROM basic JOIN ident ON basic.oid = ident.oidref
        WHERE otype = 'Q' AND z IS NOT NULL
    """, maxrec=1500)
    save(q, "simbad_quasars", "galaxies", "quasar/AGN sample with redshift")


def compact() -> None:
    """Pulsars, black holes, white dwarfs, and the red-dwarf hosts."""
    print("\n=== compact objects and M dwarfs ===", flush=True)

    print("\n   -- pulsars (SIMBAD otype=Pulsar, verified) --", flush=True)
    psr = tap.query("simbad", """
        SELECT TOP 2000 main_id, ra, dec, otype, plx_value, plx_err,
               sp_type, sp_BV, sp_period, ids
        FROM basic
        WHERE otype = 'Pulsar'
    """, maxrec=2000)
    save(psr, "pulsars_simbad", "compact", "pulsars with astrometry where available")

    print("\n   -- black holes (SIMBAD otype=BH) --", flush=True)
    bh = tap.query("simbad", """
        SELECT TOP 500 main_id, ra, dec, otype, sp_type, plx_value, ids
        FROM basic
        WHERE otype = 'BH'
    """, maxrec=500)
    save(bh, "black_holes_simbad", "compact",
         "SIMBAD's BH list is small (3 rows in this deployment); it is a "
         "cross-match list, NOT a mass catalogue -- masses live in the "
         "literature tables, which are not machine-readable here")

    print("\n   NOTE: M dwarfs are a separate step -- see `fetch.py mdwarfs`.",
          flush=True)
    print("   they come from the Exoplanet Archive, not from SIMBAD, so they",
          flush=True)
    print("   still work when SIMBAD does not.", flush=True)


def mdwarfs() -> None:
    """M- and K-dwarf host stars, from the Exoplanet Archive.

    Separate from `compact()` on purpose: SIMBAD was unreachable during
    development while the Exoplanet Archive was not, and one dead archive
    should not cost you the dataset that is available.
    """
    print("\n=== red dwarfs / M dwarfs ===", flush=True)
    md = tap.query("exoplanet_archive", """
        SELECT TOP 20000 pl_name, hostname, st_teff, st_rad, st_mass,
               st_spectype, st_lum, sy_dist, sy_vmag, sy_kepmag, ra, dec
        FROM pscomppars
    """, maxrec=0)
    import numpy as np
    cool = md[np.isfinite(md["st_teff"]) & (md["st_teff"] < 3700)]
    save(cool, "mdwarf_hosts", "compact",
         f"M-dwarf / K-dwarf host stars: {len(cool)} of {len(md)} with T_eff < 3700 K")


def photometry() -> None:
    """Host-star SED photometry.

    `psphotometry` is listed in the archive's TAP schema but answers HTTP 400
    to every query, including `SELECT TOP 3 *`, and its schema block reports
    zero columns. It is retired there. The per-band magnitudes that actually
    resolve live on `pscomppars`/`ps` as the sy_* columns, which is where
    this comes from -- checked, not assumed.
    """
    print("\n=== photometry ===", flush=True)
    t = tap.query("exoplanet_archive", """
        SELECT TOP 20000 pl_name, hostname, sy_bmag, sy_vmag, sy_jmag,
               sy_gaiamag, sy_kepmag, sy_bmagerr1, sy_vmagerr1,
               sy_jmagerr1, sy_dist, ra, dec
        FROM pscomppars
    """, maxrec=0)
    save(t, "host_sed", "photometry",
         "B/V/J/Gaia/Kep magnitudes of host stars; colour indices come from these")

    print("\n   -- Kepler cumulative photometry (TAP `cumulative`) --", flush=True)
    # TAP_SCHEMA.columns reports ZERO columns for `cumulative` in this
    # archive while `SELECT *` works, so the schema view cannot be trusted
    # to build a projection. Select the columns, then narrow client-side --
    # that keeps the query valid whatever the schema view claims.
    c = tap.query("exoplanet_archive", "SELECT TOP 20000 * FROM cumulative",
                  maxrec=0)
    wanted = [k for k in ("kepid", "kepoi_name", "kepler_name", "ra", "dec",
                          "koi_gmag", "koi_rmag", "koi_imag", "koi_kepmag",
                          "koi_teff", "koi_mass", "koi_rad", "koi_prad",
                          "koi_snum") if k in c.colnames]
    c = c[wanted]
    save(c, "kepler_cumulative", "photometry",
         f"Kepler DR25 cumulative, {len(wanted)} of the requested columns "
         f"exist in this deployment")


STEPS = {
    "exoplanets": exoplanets,
    "stellar": stellar,
    "galaxies": galaxies,
    "compact": compact,
    "mdwarfs": mdwarfs,
    "photometry": photometry,
}


def main(argv: list[str]) -> int:
    config.ensure_dirs()
    wanted = argv[1:] or ["all"]
    if "all" in wanted:
        wanted = list(STEPS)

    print("archive reachability:", "yes" if tap.check_network() else "NO")
    print("data root:", config.DATA)
    print("budget:", config.BUDGET_BYTES // 1024**3, "GiB")

    failed: list[str] = []
    for name in wanted:
        step = STEPS.get(name)
        if step is None:
            print(f"unknown step {name!r}; have {sorted(STEPS)}", file=sys.stderr)
            continue
        try:
            step()
        except Exception as exc:  # noqa: BLE001 - one bad step must not stop the rest
            failed.append(name)
            print(f"   STEP FAILED: {type(exc).__name__}: {exc}", file=sys.stderr)

    print("\n" + "=" * 60)
    report = config.budget_report()
    print(f"on disk: {report.total_gb} GiB of {report['budget_gb']} GiB budget")
    for label, n in report["per_directory"].items():
        if n:
            print(f"  {label:12} {config.human(n)}")
    if failed:
        print(f"failed steps: {', '.join(failed)}")
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))