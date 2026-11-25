# Evidence: TRAPPIST-1 b folded from the real TESS Sector 70 product

Status: **measured**. Every number below is printed by
`exoplanets/scripts/evaluate_trappist1_fold.py` from the FITS file named
here; the JSON beside this note carries the same values and the epoch-scan
curve, so nothing in this note has to be taken on trust.

Input: `TRAPPIST-1.fits` (11033280 bytes, sha256 `c4b09aa5573fdb680249c0e71ac7b42f58b6680de82b4bec3441a63a13bcbf60`), ephemeris `target_citation_ephemeris.ecsv`.

## 1 · What the fold has to work with

| quantity | value |
|---|---|
| cadences in the file | 103014 |
| no finite flux or error (downlink gaps, scattered light) | 21663 |
| flagged by a bit in the default mask (17087) | 0 |
| of those, finite — i.e. removed by the mask rather than by NaN | 0 |
| usable cadences | 81351 |
| period | 1.510826 ± 6.0e-06 d |
| epoch T0 | 322.514193 BTJD (BJD 2457322.514193) |
| transit duration | 0.601 h = 36.1 min |
| published depth | 0.7378 % |
| transits falling in the sector | 16 (cycles 1911–1926 after the reference epoch) |
| epoch error propagated to the sector | **16.6 min** = 0.46 × the transit duration |

The last row is the whole problem in one number. The archive's own error
bars say the predicted transit time is uncertain by 16.6 min when extrapolated 1926 cycles from its reference epoch, against a
transit that lasts 36.1 min. A fold that assumes the
predicted time is exact is placing a 36-minute window on a phase that the
catalog itself does not pin down.

The default TESS bitmask excludes 0 cadences here, none of
them finite: every cadence this product marks unusable carries no flux
at all, so the mask is a check on the archive's own bookkeeping rather
than an extra cut. The bits the default mask does **not** exclude are
the ones that matter for this star: Cosmic ray in optimal aperture (720 cadences, 597 of them finite), Cosmic ray in collateral data (825 cadences, 650 of them finite). Those cadences are kept,
because dropping them is a decision this note would have to defend and
the default mask does not make it.

## 2 · The fold at the archive ephemeris measures no transit

| quantity | value |
|---|---|
| in-transit / baseline cadences | 1407 / 5346 |
| depth | **+0.056 ± 0.099 %** |
| significance | +0.56 σ |

A depth of +0.056 ± 0.099 % is not a
transit. The panel's −0.895 ± 0.264 % is the same statement with worse
bookkeeping: a fold whose in-transit mean came out *brighter* than its
baseline, reported with an error bar small enough to make that look like a
3 σ result. It was not a measurement of TRAPPIST-1 b; it was a measurement
of where the fold put its window.

## 3 · Why the naive fold cannot work, in three numbers

### 3a · The bins are wider than the transit

| quantity | value |
|---|---|
| 20-bin phase width | 108.8 min |
| transit duration | 36.1 min |
| fraction of a bin that is in transit | 0.33 |
| bin-to-bin range of the folded curve | 1.46 % |
| published transit depth | 0.74 % |

A 20-bin fold of a 1.51 d period has 108.8-minute bins. The transit is
36.1 minutes, so at best a third of one bin is in transit
and the depth it shows is diluted by that third. The bin-to-bin scatter of
the folded curve (1.46 %) is twice the transit depth
(0.74 %), so the
transit is not the largest feature in the plot even where the phase is right.

### 3b · The noise is not photon noise

| bin width | robust scatter | photon scatter | correlated-noise factor |
|---|---|---|---|
| 2 min (13559 bins) | 1.427 % | 1.342 % | 1.06 × |
| 36 min, one transit (755 bins) | **0.453 %** | 0.316 % | **1.43 ×** |

At the cadence scale the error bars describe the scatter; averaged over a
transit they are 1.4× optimistic. A fold that averages down by sqrt(N) inherits that factor, and
it is the same factor that decides whether a null result is 1 σ or 3 σ.

The sector also contains a flare reaching **+26.4 %** at BTJD 3225.2036, i.e.
36× the transit
depth (86 two-minute bins above 4 σ). Nothing
in this note models that activity. It sits
411 min from the nearest predicted
transit at either phase, so no baseline window used here contains it —
but a pipeline that de-trends over the whole sector would.

### 3c · The phase is wrong, and the transit is still there

Scanning every phase offset a full period allows (1088 offsets,
2-min steps) puts one narrow feature in an otherwise flat
curve:

| quantity | value |
|---|---|
| best offset from the archive prediction | **+154.2 min** (+0.0709 cycles) |
| depth at that offset | 0.961 ± 0.099 % |
| significance before / after the trials factor | 9.7 σ / 9.0 σ |
| published depth | 0.738 % |
| difference from published | +2.26 σ |
| offset in units of the propagated epoch error | **9.3 σ** |

So the transit *is* in the file, 154 minutes from
where the archive ephemeris puts it. That displacement is 9× the epoch
uncertainty the archive's own error bars propagate, which is the honest
statement of the failure: the catalog ephemeris, extrapolated
1926 cycles,
does not place the transit where the fold needs it.

The scan is not a free parameter. Its one choice is how far from the
transit the baseline sits: here 0.6–2.5 durations, i.e. 22–90 min. Pushed out to
2.5–3.5 durations the winner stops
being unique:

| annulus | deepest offsets (significance) |
|---|---|
| near | +154.2 min (9.7 σ), next best 5.6 σ |
| far | +688.2 min (8.2 σ), +436.2 min (8.2 σ), +154.2 min (7.9 σ) |

A far baseline measures the star's slow variability instead of the local
level, so it returns several offsets of similar depth. The near annulus is
the one used, and its weakness is stated rather than hidden: a transit
displaced by more than ~1.5 durations would land inside it, which is why
the scan answers "where is the dip" and not "is the archive right".

### 3d · A period search that ignores the phase agrees

| grid | best period | duration | depth | significance |
|---|---|---|---|---|
| ±3 % around the published period | 1.51090 d | 0.50 h | 0.940 ± 0.097 % | 9.7 σ |
| blind 1–20 d | 8.81980 d | 1.50 h | 1.052 ± 0.116 % | 9.0 σ |

BLS finds the published period without being told the phase, at transit time
BTJD 3209.8102 — the same time the epoch scan found.
Two independent routes to the same phase offset is what makes it a fact
about the ephemeris rather than an artifact of one scan.

The blind 1–20 d grid returns an alias cluster near 9 d, not the b period:
TRAPPIST-1's transits overlap each other, and a wide period search on one
sector picks the deepest stack, not the right planet. That is why the
narrow grid is quoted as the diagnostic and the blind one only as a
reminder that a period search over one sector is not identification.

### 3e · It is not a PDC cotrending artifact

The same fold on the uncorrected `sap_flux` column (103014 usable cadences):

| column | depth at archive ephemeris | best offset | depth there | significance |
|---|---|---|---|---|
| `pdcsap_flux` | +0.056 ± 0.099 % | +154.2 min | 0.961 ± 0.099 % | 9.7 σ |
| `sap_flux` | +0.108 ± 0.092 % | +154.2 min | 0.910 ± 0.092 % | 9.9 σ |

Two independently reduced columns, the same phase and the same depth. The
offset is in the ephemeris, not in the cotrending.

## 4 · Can a valid transit recovery be made from this file?

**Yes**, with three
conditions, each of which is a caveat rather than a detail:

1. **The phase must come from the data, not from the catalog.** The
   offset is +154.2 min. Whether that is a period error
   or an epoch error cannot be settled from one sector: the offset is
   measured against a 1926-cycle extrapolation, but
   the sector itself spans only 16 of those cycles, so it
   has no lever arm on the period. The correction the offset implies
   (4.8 s,
   9.3× the archive's σ_P) is not
   testable here. Reporting the offset as a period measurement would be
   fabricating a result; reporting it as a phase correction is not.
2. **The bins must be shorter than the transit.** The epoch scan uses no
   bins at all — it averages the 20 s cadences inside the transit window and
   a local baseline annulus just outside it, so nothing is smeared.
3. **The depth must be quoted with the correlated noise in view.** The
   recovered 0.961 ± 0.099 %
   is +2.3 σ from the published
   0.738 %, and the transit-scale noise is
   1.4× the error bars, so the
   error bar above is already optimistic by that factor. That is agreement
   within the red noise, not a competitive measurement of the depth.

## 5 · What this note does not claim

- **No de-trending was applied.** The baseline is local and the scatter is
  quoted; a tuned pipeline would do better and would also be a different
  claim, needing its own evidence.
- **The archive is not accused of being wrong.** What is measured is a
  phase displacement between one sector and one extrapolated ephemeris.
  The cause — period precision, epoch, or a linear ephemeris applied across
  8.0 years — is not determined here.
- **One sector, one planet.** No transit-timing variation, no stellar
  activity model, and no second instrument are in this file. The SAP
  cross-check in §3e is a second reduction of the same pixels, not a second
  observation.

## 6 · Reproduce

```console
$ /Users/dawe/Developer/AstroPhysics/.venv/bin/python \
      exoplanets/scripts/fetch_tess.py TRAPPIST-1     # only if the FITS is absent
$ /Users/dawe/Developer/AstroPhysics/.venv/bin/python \
      exoplanets/scripts/evaluate_trappist1_fold.py
$ /Users/dawe/Developer/AstroPhysics/.venv/bin/python \
      exoplanets/tests/test_fold_evaluation.py
```

The JSON is byte-identical between runs on one machine: it carries no
wall-clock time, and the test suite re-renders it to prove that.
