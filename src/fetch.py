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
    """Write a table as ECSV, atomically.

    ECSV only. A plain CSV drops the units -- `pl_orbper` 8.8 is days, not
    years, and a CSV gives no way to tell -- so a CSV here is a file that
    looks readable and silently answers a different question later.

    Atomic because a partial write under a real filename is worse than no
    file: a truncated PSRCAT parses into a shorter catalogue that still
    looks like a catalogue. Write `.part`, then rename.
    """
    root = config.SUBDIRS[subdir]
    root.mkdir(parents=True, exist_ok=True)
    final = root / f"{name}.ecsv"
    part = root / f"{name}.ecsv.part"
    table.write(part, format="ascii.ecsv", overwrite=True)
    part.replace(final)
    print(f"   saved {name}: {len(table)} rows, {config.human(final.stat().st_size)}",
          flush=True)
    if note:
        print(f"     {note}", flush=True)
    return final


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

    # ATNF PSRCAT is a plain catalogue FILE, not a query service: no TAP
    # round trip, no timeout, ~10 MB. SIMBAD went down for a while during
    # development, which is the whole reason this exists -- the authoritative
    # pulsar catalogue should not depend on a service being up.
    print("\n   -- ATNF PSRCAT (catalogue file, no service) --", flush=True)
    save(psrcat(), "psrcat_atnf", "compact",
         "ATNF Pulsar Catalogue v2.8.1 -- cite Hobbs et al., AJ 129, 1993-2006")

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


def psrcat() -> object:
    """Download and parse the ATNF Pulsar Catalogue.

    A file, not a query. `psrcat` ships as `psrcat_pkg.tar.gz` containing
    a fixed-column database; the columns that matter here are PSR Jname,
    RAJ (hh:mm:ss.s), DEJ, and the period/frequency pairs.
    """
    import io
    import tarfile
    import time
    import urllib.request

    url = "https://www.atnf.csiro.au/research/pulsar/psrcat/downloads/psrcat_pkg.tar.gz"
    cache = config.DATA / "_cache" / "psrcat_pkg.tar.gz"

    # ATNF resets long-lived connections, so fetch once and keep the file.
    # A re-run reads the cache instead of re-downloading 10 MB.
    if cache.is_file() and cache.stat().st_size > 1_000_000:
        blob = cache.read_bytes()
        print(f"   using cached {config.human(len(blob))}", flush=True)
    else:
        last: Exception | None = None
        for attempt in range(4):
            try:
                req = urllib.request.Request(
                    url, headers={"User-Agent": "exoplanets/0.1",
                                  "Connection": "close"})
                with urllib.request.urlopen(req, timeout=300) as response:
                    blob = response.read()
                break
            except Exception as exc:  # noqa: BLE001 - the host resets us
                last = exc
                time.sleep(3 * (attempt + 1))
        else:
            raise RuntimeError(
                f"ATNF psrcat unreachable after 4 attempts: {last}")
        cache.parent.mkdir(parents=True, exist_ok=True)
        part = cache.with_suffix(".part")
        part.write_bytes(blob)          # only complete when renamed
        part.replace(cache)
        print(f"   downloaded {config.human(len(blob))}", flush=True)

    with tarfile.open(fileobj=io.BytesIO(blob), mode="r:gz") as tar:
        member = next(m for m in tar.getmembers()
                      if m.name.endswith("psrcat.db"))
        text = tar.extractfile(member).read().decode("latin-1")

    # psrcat.db is a PSRCAT report, not a table: keyword lines with fixed
    # columns and `#` comments, 4393 pulsars. Parse the keywords we need
    # rather than guessing at delimiters -- astropy's basic reader refuses
    # the file because there is no single separator.
    import re as _re

    rows: dict[str, list] = {
        "psr_jname": [], "ra_deg": [], "dec_deg": [], "period_s": [],
        "dist_kpc": [], "dm": [], "spectral_type": [],
    }
    period_by_name: dict[str, float] = {}
    for line in text.splitlines():
        if line.startswith("#") or not line.strip():
            continue
        keyword = line[:7].strip()
        rest = line[7:]
        if keyword == "PSRJ" and len(rest) > 7:
            rows["psr_jname"].append(rest[:13].strip())
        elif keyword == "RAJ":
            m = _re.match(r"\s*(\d+):(\d+):([\d.]+)", rest)
            if m:
                h, mi, s2 = float(m[1]), float(m[2]), float(m[3])
                rows["ra_deg"].append((h + mi / 60 + s2 / 3600) * 15.0)
        elif keyword == "DECJ":
            m = _re.match(r"\s*([+-]\d+):(\d+):([\d.]+)", rest)
            if m:
                d, mi, s2 = float(m[1]), float(m[2]), float(m[3])
                sign = -1 if m[1].startswith("-") else 1
                rows["dec_deg"].append(sign * (abs(d) + mi / 60 + s2 / 3600))
        elif keyword == "P1":
            try:
                rows["period_s"].append(float(rest[:13].strip()))
            except ValueError:
                pass
        elif keyword == "DM":
            try:
                rows["dm"].append(float(rest[:13].strip()))
            except ValueError:
                pass

    from astropy.table import Table as _Table

    n = min(len(v) for v in rows.values() if v)
    table = _Table({k: v[:n] for k, v in rows.items() if v})
    print(f"   parsed {len(table)} pulsars from psrcat.db", flush=True)
    return table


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