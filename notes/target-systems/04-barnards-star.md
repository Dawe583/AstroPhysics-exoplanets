# Barnard's star

**5.957 light-years. M3.5-4 V. Four radial-velocity planets, none of them seen in
transit.** The most snapshot-fragile system in the approved set: three of the four
planets are 2025 entries, the fourth is 2024, **every radius is a mass–radius
inference**, and only one planet carries an epoch at all.

It is also the nearest **single-star** host in the approved set: 5.957 ly with
`sy_snum = 1`, against Proxima Cen at 4.244 ly with `sy_snum = 3`.

---

## 1 · Why this system is in the approved set

Named fourth in `.ua/agent-team-plan.json:7`. The research brief calls it one of
the two **"hard truth" entries** (`.ua/target-system-research-brief.md:330-334`):
nothing here transits, so a panel built only from this system cannot imply that a
radius is something the archive measured. It is in the set precisely to stop that
implication.

---

## 2 · The system

| quantity | value | provenance |
|---|---|---|
| archive row name | `Barnard's star` (**with apostrophe**) | `quoted` `hostname`, 4 rows |
| RA / Dec (ICRS) | 269.4486144°, +4.7379808° = 17h57m47.67s, +04°44′16.7″ | `quoted` `ra`, `dec`; sexagesimal `derived`, `SkyCoord` |
| galactic | $l = 31.0482°$, $b = +14.0859°$ | `derived`, `SkyCoord.galactic` |
| distance | 1.82655 pc = **5.957 ly** | `quoted` `sy_dist`; ly `derived` at 3.261563777 ly/pc |
| parallax | 547.48 mas | `derived`, $1/$`sy_dist`; **no error in any local file** |
| spectral type | M3.5-4 V | `quoted` `st_spectype` |
| $T_\mathrm{eff}$ | 3195 K | `quoted` `st_teff` |
| $M_\star$ | 0.162 $M_\odot$ | `quoted` `st_mass` |
| $R_\star$ | 0.185 $R_\odot$ | `quoted` `st_rad` |
| $[\mathrm{Fe}/\mathrm{H}]$ | −0.56 dex | `quoted` `st_met` |
| $\log g$ | 4.9 (cgs) | `quoted` `st_logg` |
| age | **masked** | `st_age` |
| $V$, $K$, Gaia | 9.54, 4.524, 8.19511 | `quoted` `sy_vmag`, `sy_kmag`, `sy_gaiamag` |
| number of stars | 1 | `quoted` `sy_snum` |

**Naming trap.** The archive hostname is `Barnard's star`, with an apostrophe.
`data/stellar/host_stars.ecsv` has exactly **one** row for this host, and every
stellar parameter column on it is **masked** (`st_teff`, `st_rad`, `st_mass`,
`st_met`, `st_logg`, `st_age`, `st_lum`, `st_dens`; `st_spectype` is an empty
string). Only `sy_snum`, `sy_dist`, `ra` and `dec` survive. So the file that looks
like the stellar reference contains nothing usable here, and a query filtered on
`GJ 699` returns nothing in this workspace. Filter on `Barnard`.

$K = 4.524$ makes this the second-brightest $K$-band host in the set, 0.14 mag
behind Proxima Cen (4.384): it is a good radial-velocity target and has no
transits at all.

---

## 3 · The planets

| planet | method | year | $P$ [d] | $R_p$ [$R_\oplus$] | $M_p$ [$M_\oplus$] | $a$ [AU] | $T_\mathrm{eq}$ [K] | $S_\mathrm{ins}$ | $\rho$ [g cm⁻³] | $\delta$ [%] | $\tau$ [h] |
|---|---|---|---|---|---|---|---|---|---|---|---|
| b | Radial Velocity | 2024 | 3.1542 | 0.72 | 0.299 | 0.0229 | 438.0 | 6.76 | 4.4 | **masked** | **masked** |
| c | Radial Velocity | **2025** | 4.1244 | 0.743 | 0.335 | 0.0274 | 400.0 | 4.7285 | 4.49 | **masked** | **masked** |
| d | Radial Velocity | **2025** | 2.3402 | 0.694 | 0.263 | 0.0188 | 483.0 | 10.0441 | 4.32 | **masked** | **masked** |
| e | Radial Velocity | **2025** | 6.7392 | 0.637 | 0.193 | 0.0381 | 340.0 | 2.4456 | 4.1 | **masked** | **masked** |

`quoted` from `exoplanets_pscomp.ecsv`. Masked cells are `MaskedColumn` entries
and are **not** zero.

**Radius provenance: inferred / model-dependent, 0 / 4 measured.** Nothing in this
system transits; `cross-check`: 0 rows for this host in
`transiting_confirmed.ecsv` (3 354 rows searched). Every radius above is an
adopted mass–radius value, and every density inherits it.

Discovery, `quoted` from `discoverymethod`/`disc_year`/`disc_facility`/`disc_pubdate`:

| planet | method | year | facility | `disc_pubdate` |
|---|---|---|---|---|
| b | Radial Velocity | 2024 | Paranal Observatory | 2024-10 |
| c | Radial Velocity | **2025** | Gemini Observatory | 2025-03 |
| d | Radial Velocity | **2025** | Gemini Observatory | 2025-03 |
| e | Radial Velocity | **2025** | Gemini Observatory | 2025-03 |

`derived`: the naming is a trap of its own. The archive's `Barnard b` is the
2024-10 planet. The local files carry no other naming history for this host, so
whether an earlier candidate ever carried the letter `b` cannot be checked here —
and is not asserted.

---

## 4 · Ephemeris

| planet | $P \pm \sigma_P$ [d] | $T_0$ (BJD−2 450 000) | $\sigma_{T_0}$ [d] | $e$ | $b_\mathrm{imp}$ |
|---|---|---|---|---|---|
| b | 3.1542 ± 0.0004 | 460139.204 | ± 0.149 | 0.03 | **absent** |
| c | 4.1244 ± 0.0006 | **absent** | **absent** | 0.08 | **absent** |
| d | 2.3402 ± 0.0003 | **absent** | **absent** | 0.04 | **absent** |
| e | 6.7392 ± 0.003 | **absent** | **absent** | 0.04 | **absent** |

`quoted` from `target_citation_ephemeris.ecsv`. Eccentricity is present for all
four with **no uncertainty**; impact parameter and transit epoch are absent for
three of four.

**No epoch for c, d or e means no phase is known from these files at all** — the
RV phase is a free parameter of the published fit, and only b's is recorded.

**b's epoch is not a transit ephemeris.** b is radial-velocity only and absent
from `transiting_confirmed.ecsv`; the local files do not say whether the value is
a fitted conjunction time or archive bookkeeping. **Do not phase-fold photometry
on it.** The same caveat applies to every epoch in this system: none of these
planets has been seen to transit.

Timing extrapolation, `derived` after $N = 10\,\mathrm{yr}/P$ cycles. The table
gives the **period term alone**, $N\,\sigma_P$:

| planet | $N$ in 10 yr | $N\,\sigma_P$ [min] |
|---|---|---|
| b | 1158 | 667 |
| c | 886 | 765 |
| d | 1561 | 674 |
| e | 542 | 2341 |

b's $\sigma_{T_0} = 0.149$ d (215 min) adds in quadrature to **701 min**; c, d
and e have no epoch, so their numbers stand.

These run from **11 h to 39 h**. The 2025 periods are precise enough to name a
planet and far too imprecise to predict when anything happens. For an RV campaign
that is irrelevant; for any timing claim it is disqualifying.

---

## 5 · Cross-checks

There is no transit depth and no duration to test, so the depth/duration check used
in `01-trappist-1.md` §5 **cannot be run for any planet in this system**. That
absence is itself the finding.

The one internal test available is the density column, which is not independent:
$\rho = 5.514\,(M_p/M_\oplus)/(R_p/R_\oplus)^3$ g cm⁻³.

| planet | $\rho$ quoted | $\rho$ from $M_p$, $R_p$ | ratio |
|---|---|---|---|
| b | 4.4 | 4.418 | 0.996 |
| c | 4.49 | 4.503 | 0.997 |
| d | 4.32 | 4.338 | 0.996 |
| e | 4.1 | 4.117 | 0.996 |

`cross-check`: `pl_dens` is $M/R^3$ by construction and agrees to 0.4 %. It
therefore carries **no information beyond the radius and the mass**, and it cannot
arbitrate the radius: if a radius is wrong, the density is wrong in the same
proportion and the table stays self-consistent. A figure that shows density as
independent evidence is showing the same inference twice.

---

## 6 · Citations carried by the local slice

| what | reference | bibcode |
|---|---|---|
| `pl_refname`, all 4 planets | Basant et al. 2025 | `2025ApJ...982L...1B` |
| `st_refname`, all 4 planets | González Hernández et al. 2024 | `2024A&A...690A..79G` |

Bibcodes `quoted` from `pl_bibcode_from_refname` / `st_bibcode_from_refname` in
`target_citation_refs.ecsv` (parsed from the ADS link inside the `refname`; there
is no `pl_bibcode` column —
`target_citation_ephemeris.provenance.json:12-20`).

`derived`: the archive splits the provenance for this system — **planet**
parameters from a 2025 paper, **stellar** parameters from the 2024 paper that
matches b's `disc_pubdate` (2024-10). So even planet b, announced in 2024, carries
2025 adopted planet parameters. All four planets are **snapshot-dependent** until
Basant et al. 2025 is read.

**No ADS abstract was read.** Neither paper's content is known to these notes
beyond what the archive adopted.

---

## 7 · What is still unknown

1. **Three of four planets are 2025 entries** — c, d, e. `snapshot-dependent`:
   periods, masses, eccentricities and existence must be re-read from Basant et
   al. 2025 before any figure uses them. All four share one `pl_refname` in the
   slice, so this is **one check, not four**.
2. **No measured radius anywhere.** §3. Every radius, density and derived quantity
   is model-dependent.
3. **No transit.** Non-detection, not a proof of non-transiting geometry: no
   inclination, no impact parameter, no depth, no duration.
4. **No epoch for c, d, e**, and b's epoch carries ± 0.149 d. §4.
5. **No age.** Masked. A −0.56 dex, 0.16 $M_\odot$ star of unknown age is an
   unconstrained activity host.
6. **No radial-velocity time series.** `data/rv/` does not exist; four masses rest
   on semi-amplitudes nobody here has seen, at 0.19–0.34 $M_\oplus$ — small
   signals, on a star whose activity state is in no local file.
7. **No activity indicators** (Hα, $S$-index, flare rate) and no rotation period.
8. **`host_stars.ecsv` is empty for this host** — one row, every stellar parameter
   column masked. §2. Any pipeline that reads host parameters from that file gets
   nothing for this system and will silently fall back to whatever default it has.

---

## 8 · Reproducibility

Read locally with `astropy.table.Table.read` and `SkyCoord`; **no network call
was made** while writing this note.

```
data/transits/exoplanets_pscomp.ecsv         9303ab56c2a8245f6393b5f405ae25b25e4ff21a520a274be7a4ed9a19de51e2
data/transits/target_citation_ephemeris.ecsv 35b4f6c2a76a12be91b05f22fbb3f3f1d7c7f68df3b4dcb0ddc4a17c45cc8273
data/transits/target_citation_refs.ecsv      488c43365161334228ebb2c311f7e19ebe924adcea2be0ecc24401b49c7a7d8f
data/transits/transiting_confirmed.ecsv      4847398a9c625d2553c677fee2888c0251e1bda5da23fe599b5123cd680b6d87
```

`numeric`, `shasum -a 256`. Rows used: `hostname == "Barnard's star"` (apostrophe
included) — 4 rows in `exoplanets_pscomp.ecsv`, 4 in each slice, 0 in
`transiting_confirmed.ecsv`. Snapshot mtime 2026-10-04T01:03:44+0200 for the
`pscomppars` file; the slices were written 2026-11-25T00:40:55+0100 with
`retrieved_utc` 2026-11-24T23:40:52Z
(`target_citation_ephemeris.provenance.json:4`). TAP query text:
`target_citation_ephemeris.provenance.json:26` and `:95`. Full table of input
hashes and mtimes: [`README.md`](README.md) §5.
