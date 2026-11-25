# Evidence: one real TESS light curve, downloaded from MAST

Status: **verified**. The file in this directory is byte-identical to the MAST
archive product: its sha256 and its SPOC header (`ORIGIN = 'NASA/Ames'`,
`TICID`) are the archive's own, and the digest below is recomputed from the file
on disk by the test in `exoplanets/tests/test_tess_download.py`. It was
downloaded **once**; the digest has not been independently reproduced from a
second download, so a re-download is the check, not a formality.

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
```

## Product identity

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

## Header read back from the saved file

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

## Measured, not quoted

Derived from the saved file by `summarise()` in `scripts/fetch_tess.py`. Two
counts and two spans, because they answer different questions:

| quantity | value |
|---|---|
| cadences in the observation (`n_cadences`) | 103 014 |
| cadence span (`time_span_total_days`) | **25.4647 d**, BTJD 3208.3597 → 3233.8243 |
| usable cadences (`n_points`, finite **and** unmasked) | 81 351 |
| usable-flux span (`time_span_days`) | **23.8087 d**, BTJD 3209.1161 → 3232.9248 |
| unusable cadences | 21 663 (NaN, i.e. downlink gaps and scattered-light events; kept, not silently dropped) |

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

## What is and is not committed

The 11 MiB FITS is a **reproducible local artifact, deliberately not tracked**.
`exoplanets/.gitignore` ignores `data/photometry/tess/*.fits`, so a clone has the
provenance but not the binary; `fetch_tess.py` re-creates the file and the sha256
above is the check that it is the same one. What is tracked: this note, the
`TRAPPIST-1.json` sidecar, the script, and its test.

## Reproduce

```console
$ /Users/dawe/Developer/AstroPhysics/.venv/bin/python exoplanets/scripts/fetch_tess.py TRAPPIST-1
$ shasum -a 256 exoplanets/data/photometry/tess/TRAPPIST-1.fits
c4b09aa5573fdb680249c0e71ac7b42f58b6680de82b4bec3441a63a13bcbf60
$ /Users/dawe/Developer/AstroPhysics/.venv/bin/python exoplanets/tests/test_tess_download.py
```

The sha256 must match. If it does not, MAST has re-reduced the sector and the
numbers above must be re-derived — do not cite the old ones.

## Tests

`exoplanets/tests/test_tess_download.py` — 13 checks, all `[OK]`:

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
- **the downloaded product still matches its own provenance**: file name,
  sha256, byte count, usable and total cadence counts, both time spans, median
  flux, `time_format == btjd`, monotonic time — skipped when no download exists

The download itself is not unit-tested: it needs the network. That is what this
note is for.

## Caveats and open items

- L 98-59 is in the allow-list but **has not been downloaded yet** — only one
  target was required. Same command with `L 98-59`.
- Sector 70 only, and that is the archive's whole offering, not a filter this
  script applied: `search_lightcurve("TRAPPIST-1", mission="TESS")` returns
  **3** products in total — SPOC sector 70 at 20 s and 120 s, plus one
  TESS-SPOC sector 70 FFI product. A multi-sector TRAPPIST-1 light curve cannot
  be built from MAST.
- No flux calibration or contamination correction was applied; `PDCVAR` 0.99
  is high, which is consistent with TRAPPIST-1's flare activity and should be
  looked at before any transit-depth claim is made from this file alone.
