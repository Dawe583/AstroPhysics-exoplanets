# Evidence: real TESS light curves, downloaded from MAST

Status: **verified**, two products. Each file in this directory is byte-identical
to the MAST archive product: its sha256 and its SPOC header (`ORIGIN =
'NASA/Ames'`, `TICID`) are the archive's own, and every number below is
recomputed from the file on disk by `exoplanets/tests/test_tess_download.py`.
Each was downloaded **once**; no digest here has been independently reproduced
from a second download, so a re-download is the check, not a formality.

| target | sector | cadence | obsid | file | sha256 |
|---|---|---|---|---|---|
| TRAPPIST-1 | 70 (2023) | 20 s | 191170040 | `TRAPPIST-1.fits` | `c4b09aa5…bcbf60` |
| L 98-59 | 2 (2018) | 120 s | 60867465 | `L-98-59.fits` | `516d3ee2…6ba8d4` |

Recorded: 2026-11-25, machine `dawe` (macOS, Python 3.14.0, lightkurve 2.6.0,
astropy 8.0.1, numpy 2.5.3).

## What was run

```console
$ /Users/dawe/Developer/AstroPhysics/.venv/bin/python exoplanets/scripts/fetch_tess.py TRAPPIST-1
searching MAST: target='TRAPPIST-1' mission=TESS author=SPOC
saved data/photometry/tess/TRAPPIST-1.fits (10.5 MiB)
saved data/photometry/tess/TRAPPIST-1.json
{ ...provenance JSON, reproduced verbatim in TRAPPIST-1.json... }
EXIT=0

$ /Users/dawe/Developer/AstroPhysics/.venv/bin/python exoplanets/scripts/fetch_tess.py "L 98-59"
searching MAST: target='L 98-59' mission=TESS author=SPOC
saved data/photometry/tess/L-98-59.fits (1.9 MiB)
saved data/photometry/tess/L-98-59.json
{ ...provenance JSON, reproduced verbatim in L-98-59.json... }
EXIT=0
```

## TRAPPIST-1 · product identity

| field | value |
|---|---|
| target | TRAPPIST-1 |
| TIC | 278892590 |
| obsid (MAST) | 191170040 |
| MAST product | `tess2023263165758-s0070-0000000278892590-0265-a_fast-lc.fits` |
| author / mission | SPOC / TESS Sector 70 (2023) |
| exposure | 20 s (fine cadence) |
| file here | `TRAPPIST-1.fits`, 11 033 280 bytes |
| sha256 | `c4b09aa5573fdb680249c0e71ac7b42f58b6680de82b4bec3441a63a13bcbf60` |
| flux column | `pdcsap_flux` (electron / s) |

The archive listed two SPOC products for this target — obsid 191170040 (20 s) and
191170044 (120 s), same sector 70 — plus one TESS-SPOC FFI product.
`fetch_tess.py` takes `search_lightcurve()` result `[0]`, which is the 20 s
product; that choice is deterministic but it is a choice, not a coincidence. The
sidecar's `n_products_found: 2` counts the SPOC-filtered search
(`author='SPOC'`), not the 3 products the mission-only search returns.

## TRAPPIST-1 · header read back from the saved file

```
PRIMARY    TICID = 278892590   OBJECT = 'TIC 278892590'   SECTOR = 70
           ORIGIN = 'NASA/Ames'
LIGHTCURVE TIMESYS = 'TDB'     BJDREFI = 2457000   PDCVAR = 0.9936466367328103
           TIMEDEL = 0.0002314814814814815 d  (= 20 s)
```

`FLUX_ORIGIN = 'pdcsap_flux'` and the `btjd` time format are not FITS keywords
here: lightkurve sets them in the `LightCurve.meta` it builds when reading the
file. They are recorded in the JSON sidecar from that metadata.

`ORIGIN = 'NASA/Ames'` is the check that the copy is the archive's own file.
An earlier version of the script wrote the curve with `LightCurve.to_fits()`,
which relabels the product `ORIGIN = 'Unofficial data product'` and drops
`TICID` — a file that can no longer be matched against MAST. That is why the
script now copies the bytes instead of re-encoding them.

## TRAPPIST-1 · measured, not quoted

Derived from the saved file by `summarise()` (lightkurve's view) and
`archive_facts()` (the file's own rows) in `scripts/fetch_tess.py`. Two counts
and two spans, because they answer different questions:

| quantity | value |
|---|---|
| rows in the archive file (`n_rows_archive`) | 110 040 |
| rows carrying a `QUALITY` flag (`n_quality_flagged`) | 29 932 |
| cadences after lightkurve's default quality mask (`n_cadences`) | 103 014 |
| cadence span (`time_span_total_days`) | **25.4647 d**, BTJD 3208.3597 → 3233.8243 |
| usable cadences (`n_points`, finite **and** unmasked) | 81 351 |
| usable-flux span (`time_span_days`) | **23.8087 d**, BTJD 3209.1161 → 3232.9248 |
| unusable cadences among the kept ones | 21 663 (NaN, i.e. downlink gaps and scattered-light events; kept, not silently dropped) |

`n_cadences` is **not** the archive's row count: `lk.read()` applies its default
quality bitmask, which removed 7 026 of the 110 040 rows here. Both numbers are
in the sidecar because the difference is otherwise invisible, and the tests
assert `n_cadences <= n_rows_archive` rather than pretending they are one fact.

The observation is 1.66 d longer than the span of usable data, and that
difference sits at the two ends: the first usable cadence is 0.76 d after the
first cadence, the last usable one 0.90 d before the last. `n_points` and
`time_span_days` are the original field names and still mean the usable set; the
sidecar was rewritten from this file after the split, with `sha256` and
`fits_bytes` re-verified against the file first.

- median `pdcsap_flux` **414.32 e-/s**, median uncertainty **13.64 e-/s**
  → median S/N per 20 s cadence ≈ 30
- no normalisation, no de-trending, no outlier rejection applied: this is the
  archive product, so a later panel that plots it can cite exactly this file

## Independent cross-check of the star's identity

MAST's own naming is not evidence that the star is TRAPPIST-1. Checked against
the NASA Exoplanet Archive (`pscomppars`, via `src/tap.py`):

| source | TIC | RA (deg) | Dec (deg) |
|---|---|---|---|
| SPOC header of this file | 278892590 | 346.6224975 | −5.0413435 |
| Exoplanet Archive, hostname='TRAPPIST-1' | TIC 278892590 | 346.6263919 | −5.0434618 |

TIC identifiers agree exactly. The 15.96″ position difference is the expected
consequence of TRAPPIST-1's large proper motion (≈1.03″/yr) between the epochs
behind the two catalogues, not a mismatch — the TIC match is the identity
proof; the position is reported here only so nobody mistakes the offset for a
problem.

## L 98-59 · product identity

| field | value |
|---|---|
| target | L 98-59 |
| TIC | 307210830 |
| obsid (MAST) | 60867465 |
| MAST product | `tess2018234235059-s0002-0000000307210830-0121-s_lc.fits` |
| author / mission | SPOC / TESS Sector 02 (2018) |
| exposure | 120 s (2-minute cadence) |
| file here | `L-98-59.fits`, 2 004 480 bytes |
| sha256 | `516d3ee2210ba33214026ac1255d06e112723c6053f5a33872f457b0526ba8d4` |
| flux column | `pdcsap_flux` (electron / s) |

The SPOC-filtered search returned **47** products for this target
(`n_products_found`). `fetch_tess.py` takes `search_lightcurve()` result `[0]`,
which is Sector 2 at 120 s — deterministic, but a choice: one sector is on disk,
not the target's whole TESS coverage. A multi-sector curve is a separate
decision, not something this file already contains.

### L 98-59 · header read back from the saved file

```
PRIMARY    TICID = 307210830   OBJECT = 'TIC 307210830'   SECTOR = 2
           ORIGIN = 'NASA/Ames'   TELESCOP = 'TESS'   INSTRUME = 'TESS Photometer'
           DATE-OBS = 2018-08-23T14:32:31.167   DATE-END = 2018-09-20T00:17:57.374
           RA_OBJ = 124.531756290083   DEC_OBJ = -68.3129998725044
           PMRA = 94.7675   PMDEC = -340.47
LIGHTCURVE TIMESYS = 'TDB'   BJDREFI = 2457000   PDCVAR = 0.978014621952536
           TIMEDEL = 0.001388888888888889 d  (= 120 s)
           TSTART = 1354.10671702604   TSTOP = 1381.513270352506
```

`ORIGIN = 'NASA/Ames'` again identifies the copy as the archive's own product,
and `TICID` is what makes the file's identity checkable without trusting a name.

### L 98-59 · measured, not quoted

| quantity | value |
|---|---|
| rows in the archive file (`n_rows_archive`) | 19 737 |
| rows carrying a `QUALITY` flag (`n_quality_flagged`) | 2 159 |
| cadences after lightkurve's default quality mask (`n_cadences`) | 18 300 |
| cadence span (`time_span_total_days`) | **27.4052 d**, BTJD 1354.1074 → 1381.5126 |
| usable cadences (`n_points`, finite **and** unmasked) | 17 578 |
| usable-flux span (`time_span_days`) | **26.3635 d**, BTJD 1354.1074 → 1380.4709 |
| unusable cadences among the kept ones | 722 (all NaN; one downlink gap > 0.1 d) |

The 1 437 rows lightkurve's default bitmask removed are the difference between
19 737 and 18 300; all 2 159 flagged rows have a NaN `pdcsap_flux`, and 722 of
them survive the mask as masked cells. Read `n_cadences` as "rows lightkurve
kept", never as "cadences observed".

- median `pdcsap_flux` **24 626.20 e-/s**, median uncertainty **18.87 e-/s**
  → median S/N per 120 s cadence ≈ **1 305**
- `PDCVAR` 0.978: no normalisation, no de-trending, no outlier rejection applied
- the observation trails off: usable data ends 1.04 d before the last cadence,
  the leading edge is usable from the first cadence

### L 98-59 · what the sector covers

Predicted transit times from `data/transits/target_citation_ephemeris.ecsv`
inside the BJD window 2458354.107 → 2458381.513 (quoted $P$, $T_0$, no
free parameters, so this is a count and not a fit):

| planet | $P$ [d] | transits in this sector |
|---|---|---|
| b | 2.253114 | 12 |
| c | 3.6906764 | 7 |
| d | 7.450729 | 4 |

`e` and `f` are radial-velocity planets with no measured radius, so their
$T_0$ values are not transit epochs and are not counted here.

### L 98-59 · independent cross-check of the star's identity

Same check as for TRAPPIST-1, against `pscomppars` via `src/tap.py`:

| source | TIC | RA (deg) | Dec (deg) |
|---|---|---|---|
| SPOC header of this file | 307210830 | 124.5317563 | −68.3130000 |
| Exoplanet Archive, hostname='L 98-59' | TIC 307210830 | 124.5328604 | −68.3144658 |

TIC identifiers agree exactly. The 5.48″ position offset lies in the direction
of the catalogued proper motion (94.77, −340.47 mas/yr ⇒ 353.4 mas/yr ⇒ ≈15.5 yr
of motion), i.e. the two catalogues quote positions at different epochs. The TIC
match is the identity proof; the offset is reported only so nobody mistakes it
for a mismatch.

## What is and is not committed

Both FITS files — 11 MiB and 1.9 MiB — are **reproducible local artifacts,
deliberately not tracked**. `exoplanets/.gitignore` ignores
`data/photometry/tess/*.fits`, so a clone has the provenance but not the binary;
`fetch_tess.py` re-creates the file and the sha256 above is the check that it is
the same one. What is tracked: this note, both `*.json` sidecars, the script, and
its test.

## Reproduce

```console
$ /Users/dawe/Developer/AstroPhysics/.venv/bin/python exoplanets/scripts/fetch_tess.py TRAPPIST-1
$ /Users/dawe/Developer/AstroPhysics/.venv/bin/python exoplanets/scripts/fetch_tess.py "L 98-59"
$ shasum -a 256 exoplanets/data/photometry/tess/*.fits
c4b09aa5573fdb680249c0e71ac7b42f58b6680de82b4bec3441a63a13bcbf60  TRAPPIST-1.fits
516d3ee2210ba33214026ac1255d06e112723c6053f5a33872f457b0526ba8d4  L-98-59.fits
$ /Users/dawe/Developer/AstroPhysics/.venv/bin/python exoplanets/tests/test_tess_download.py
```

The sha256 must match. If it does not, MAST has re-reduced the sector and the
numbers above must be re-derived — do not cite the old ones.

## Tests

`exoplanets/tests/test_tess_download.py` — 17 checks, all `[OK]`:

- `summarise()` numbers on a synthetic curve with hand-computed answers
  (100 points, 27 d span, median 1.0 not the mean)
- `summarise()` separates the total cadence span from the usable-flux span
- `summarise()` ignores a masked cell even when the bytes behind it are finite
- `summarise()` rejects a time axis that is not days, and refuses a curve with
  no usable flux
- target allow-list rejects `Betelgeuse` before the network is touched
- a failed `download_all` (empty list or `None`) is a named error, not an
  `IndexError`
- provenance sidecar round-trips and leaves no `.part` file behind
- `sha256_of()` against a known digest (`b"abc"`)
- product paths stay inside the owned tree
- `archive_facts()` reads TICID, SECTOR, ORIGIN, TIMEDEL, row count and
  quality-flag count from a synthetic FITS, and refuses a file with no `TICID`
- `check_tic()` refuses a MAST row whose file names a different TIC
- **each downloaded product still matches its own provenance**: file name,
  sha256, byte count, usable and total cadence counts, both time spans, median
  flux, `time_format == btjd`, monotonic time — skipped when no download exists
- **each downloaded product's identity matches the archive header**: the
  sidecar's `fits_ticid`/`fits_sector`/`fits_origin`/`timedel_d`/row counts equal
  what the file itself says, `ORIGIN == 'NASA/Ames'`, the header TIC equals the
  sidecar's search-row TIC, and `n_points <= n_cadences <= n_rows_archive`

The download itself is not unit-tested: it needs the network. That is what this
note is for.

## Caveats and open items

- One sector per target, and for L 98-59 that is `result[0]` of a 47-product
  search, not the target's full TESS coverage. Nothing here is a multi-sector
  light curve.
- Sector 70 is TRAPPIST-1's whole archive offering, not a filter this script
  applied: `search_lightcurve("TRAPPIST-1", mission="TESS")` returns **3**
  products in total — SPOC sector 70 at 20 s and 120 s, plus one TESS-SPOC
  sector 70 FFI product. A multi-sector TRAPPIST-1 light curve cannot be built
  from MAST.
- No flux calibration or contamination correction was applied; `PDCVAR` 0.99
  for TRAPPIST-1 is high, which is consistent with its flare activity and should
  be looked at before any transit-depth claim is made from this file alone.
- L 98-59's sector covers 12 / 7 / 4 predicted transits of b / c / d, so it is
  enough to attempt a fold — but the fold validity problem recorded in
  `EVIDENCE/trappist1-b-fold.md` applies here too and has not been solved.
