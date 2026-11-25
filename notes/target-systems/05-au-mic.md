# AU Mic

**31.71 light-years. M1 V. A 19 Myr-old star with a debris disc, two transiting
planets, one TTV planet and one radial-velocity planet.** The brightest host in the
set at $V = 8.81$ — and the one whose rows **do not agree with each other about the
star**.

---

## 1 · Why this system is in the approved set

Named fifth in `.ua/agent-team-plan.json:8`. The research brief calls it one of the
two **"hard truth" entries** (`.ua/target-system-research-brief.md:330-334`): two
of four planets have no orbit geometry at all, and the host is a 19 Myr active M
dwarf whose starspots and debris disc change how a transit must be detrended. It
is in the set because it is the case where a naive light-curve fit produces a
plausible wrong answer.

It is also the easiest target for actual photometry: 8 magnitudes brighter than
TRAPPIST-1, and both transits are deep (0.25 % and 0.085 %).

---

## 2 · The system — and why the host parameters are ambiguous

The four `pscomppars` rows carry **three different sets of stellar parameters**,
because each row quotes its own reference's star. Coordinates, distance and
spectral type agree on all four rows; nothing else does.

| quantity | row for b, c | row for d | row for e | provenance |
|---|---|---|---|---|
| archive row name | `AU Mic` | `AU Mic` | `AU Mic` | `quoted` `hostname` |
| RA / Dec (ICRS) | 311.2911369°, −31.34245° = 20h45m09.87s, −31°20′32.8″ | same | same | `quoted` `ra`, `dec`; sexagesimal `derived` |
| galactic | $l = 12.6530°$, $b = -36.8040°$ | same | same | `derived`, `SkyCoord.galactic` |
| distance | 9.72210 pc = **31.709 ly** | same | same | `quoted` `sy_dist`; ly `derived` |
| parallax | 102.86 mas | same | same | `derived`, $1/$`sy_dist`; no error anywhere |
| spectral type | M1 V | M1 V | M1 V | `quoted` `st_spectype` |
| $T_\mathrm{eff}$ | **3540 K** | **3678 K** | **3665 K** | `quoted` `st_teff` |
| $M_\star$ | **0.635 $M_\odot$** | **0.51 $M_\odot$** | **0.60 $M_\odot$** | `quoted` `st_mass` |
| $R_\star$ | **0.862 $R_\odot$** | **0.744 $R_\odot$** | **0.82 $R_\odot$** | `quoted` `st_rad` |
| $[\mathrm{Fe}/\mathrm{H}]$ | +0.01 | +0.23 | +0.12 | `quoted` `st_met` |
| $\log g$ | 4.37 | 4.404 | 4.52 | `quoted` `st_logg` |
| age | **0.019 Gyr** | **0.0201 Gyr** | **0.0185 Gyr** | `quoted` `st_age` |
| $V$, $K$, Gaia | 8.81, 4.529, 7.84038 | same | same | `quoted` `sy_*` |
| number of stars | 1 | 1 | 1 | `quoted` `sy_snum` |

**This is the single most important table in this note.** There is no such thing
as "the host star" of AU Mic in this snapshot: $R_\star$ is 0.744 or 0.862
$R_\odot$ depending on which row you read, a 14 % difference that propagates
directly into every radius, density and transit depth. **Pick a row, say which,
and never mix.** This note uses the **b/c row** ($T_\mathrm{eff}$ 3540 K,
$R_\star$ 0.862, age 19 Myr) whenever a single star is needed, and says so each
time.

Age 0.019 Gyr = **19 Myr** on the b/c row. All three rows agree that this is a
young star (~18.5–20 Myr) — the one thing they agree on, and the fact that
dominates everything else about the system.

`host_stars.ecsv` holds **19 rows** for this host with $T_\mathrm{eff}$
3540–3992.36 K and $R_\star$ 0.614–0.862 $R_\odot$. An average over that file is
not a stellar parameter; it is an average of 19 papers.

---

## 3 · The planets

| planet | method | year | $P$ [d] | $R_p$ [$R_\oplus$] | $M_p$ [$M_\oplus$] | $a$ [AU] | $T_\mathrm{eq}$ [K] | $S_\mathrm{ins}$ | $\rho$ [g cm⁻³] | $\delta$ [%] | $\tau$ [h] |
|---|---|---|---|---|---|---|---|---|---|---|---|
| b | Transit | 2020 | 8.463446 | 4.79 | 8.99 | 0.07 | 554.8 | 21.2 | 0.49 | 0.249 | 3.24 |
| c | Transit | 2021 | 18.859023 | 2.79 | 14.46 | 0.119 | 424.7 | 7.3 | 3.9 | 0.085 | 4.29 |
| d | Transit Timing Variations | 2023 | 12.73596 | 1.02 | 1.053 | **masked** | **masked** | **masked** | 5.45 | **masked** | **masked** |
| e | Radial Velocity | **2025** | 33.11 | 4.87 | 21.1 | **masked** | **masked** | **masked** | 1.0 | **masked** | **masked** |

`quoted` from `exoplanets_pscomp.ecsv`. Masked cells are `MaskedColumn` entries
and are **not** zero.

**Radius provenance.**

| planet | radius is | why |
|---|---|---|
| b, c | **measured** | transit depth + stellar radius (depth and duration both present) |
| d | **transit-detected, not verifiable locally** | found by TTV, which presupposes transits, but the row carries **no depth, no duration and no $a$**, so the 1.02 $R_\oplus$ cannot be checked against a depth inversion from these files. Treat it as an adopted value. |
| e | **inferred / model-dependent** | radial velocity only; no depth, no duration, no orbit geometry. `pl_rade` is a mass–radius value. |

$M_p$ for d is a **TTV inference** — it comes from the timing of other planets'
transits, not from the planet's own signal. That is a different kind of number from
b's and c's RV masses, and a table that prints the four masses in one column
without saying so is wrong about d.

Discovery, `quoted` from `discoverymethod`/`disc_year`/`disc_facility`/`disc_pubdate`:

| planet | method | year | facility | `disc_pubdate` |
|---|---|---|---|---|
| b | Transit | 2020 | Transiting Exoplanet Survey Satellite (TESS) | 2020-06 |
| c | Transit | 2021 | Transiting Exoplanet Survey Satellite (TESS) | 2021-05 |
| d | Transit Timing Variations | 2023 | Multiple Observatories | 2023-12 |
| e | Radial Velocity | **2025** | Mauna Kea Observatory | 2025-08 |

---

## 4 · Ephemeris

| planet | $P \pm \sigma_P$ [d] | $T_0$ (BJD−2 450 000) | $\sigma_{T_0}$ [d] | $e$ | $b_\mathrm{imp}$ |
|---|---|---|---|---|---|
| b | 8.463446 ± 0.000005 | 458330.350878 | +0.000535 / −0.000503 | 0.07 | 0.502 |
| c | 18.859023 +0.000022 / −0.000024 | 458342.223325 | +0.001085 / −0.001105 | 0.18 | 0.259 |
| d | 12.73596 ± 0.00793 | **absent** | **absent** | 0.00305 | **absent** |
| e | 33.11 ± 0.06 | 459118.5 | ± 1.4 | **absent** | **absent** |

`quoted` from `target_citation_ephemeris.ecsv`. This is the **only system in the
set with an asymmetric period error** (c), and one of two with asymmetric epoch
errors (b and c here, Proxima Cen b), which is what a real fit produces.
Eccentricity has **no uncertainty** anywhere in this slice.

**b and c have the best ephemeris in the set**: $\sigma_{T_0} \sim 1$ minute and
$\sigma_P$ of 5 × 10⁻⁶ d = **0.43 s** (b) and 2.2 × 10⁻⁵ d = **1.9 s** (c).
`derived`: after 10 yr of extrapolation (432 and 194 cycles) the period term
alone contributes 3.1 and 6.1 min; adding $\sigma_{T_0}$ (0.77 and 1.6 min) gives
**3.2 and 6.3 min**.

**d and e do not.** d has no epoch at all and $\sigma_P = 0.00793$ d (11.4 min);
e has a ± 1.4 d epoch and $\sigma_P = 0.06$ d. `derived` from the period term
alone after 10 yr (287 and 110 cycles): **3 275 min and 9 531 min** — two days
and six days. Including e's 1.4 d epoch error (2 016 min) raises e to
**9 742 min**. Any timing statement about d or e is unsupported by these files.

**e's epoch is not a transit ephemeris.** e is radial-velocity only: no depth, no
duration, no impact parameter, and no row in `transiting_confirmed.ecsv`. The
local files do not say what the ± 1.4 d epoch is. **Do not phase-fold photometry
on it.**

$e = 0.00305$ for d is essentially circular — smaller than every other quoted value
in the set except TRAPPIST-1 g (0.00208) and the two Proxima Cen zeros — and is
almost certainly an adopted value rather than a measurement, but the local files do
not say so. `e = 0.18` for c is the largest in the set and has no error bar; it is
the only planet here where eccentricity materially changes a transit duration.

---

## 5 · Cross-checks

Same test as `01-trappist-1.md` §5, using the **b/c host row**
($R_\star = 0.862\,R_\odot$): $\delta = k^2$ and
$T_{14} = (P/\pi)\arcsin[(R_\star/a)\sqrt{(1+k)^2 - b_\mathrm{imp}^2}]$.

| planet | $\delta$ quoted | $k^2$ [%] | ratio | $\tau$ quoted [h] | $T_{14}$ [h] | ratio |
|---|---|---|---|---|---|---|
| b | 0.249 | 0.2595 | 0.959 | 3.240 | 3.420 | 0.947 |
| c | 0.085 | 0.0881 | 0.965 | 4.290 | 4.838 | 0.887 |

**Neither planet passes at the level TRAPPIST-1 and L 98-59 b/c do.** Both quoted
values sit **4–5 % (b) and 3.5–11 % (c) below** what the same row's $R_\star$, $R_p$
and $a$ predict. The deficits go in the same direction, which is not what a random
error would do, and with $b_\mathrm{imp} = 0.502$ and $0.259$ the transits are full
($b + k = 0.553$ and $0.289$), so this is **not** a grazing effect.

Whether the cause is a different adopted $R_\star$ or a different photometric
bandpass is `NOT IN LOCAL DATA`. What is certain is that the row mixes columns from
more than one solution — the same hazard proven outright for L 98-59 d in
`02-l-98-59.md` §5.

The density check $\rho = 5.514\,(M_p/M_\oplus)/(R_p/R_\oplus)^3$ behaves
differently by planet:

| planet | $\rho$ quoted | $\rho$ from $M_p$, $R_p$ | ratio |
|---|---|---|---|
| b | 0.49 | 0.451 | 1.086 |
| c | 3.9 | 3.672 | 1.062 |
| d | 5.45 | 5.471 | 0.996 |
| e | 1.0 | 1.007 | 0.993 |

For d and e it closes to 0.5 %, which only proves the density is $M/R^3$ of the
same adopted pair. For b and c it is off by **6–9 %**, far outside the rounding of
three-significant-figure values, so `pl_dens` was computed from different
underlying numbers than the quoted `pl_bmasse`/`pl_rade`. **Another sign that a
single `pscomppars` row is not one coherent solution.**

---

## 6 · Citations carried by the local slice

| planet | `pl_refname` | `st_refname` |
|---|---|---|
| b, c | Mallorquín et al. 2024 — `2024A&A...689A.132M` | Mallorquín et al. 2024 — `2024A&A...689A.132M` |
| d | Wittrock et al. 2023 — `2023AJ....166..232W` | Wittrock et al. 2023 — `2023AJ....166..232W` |
| e | Donati et al. 2025 — `2025A&A...700A.227D` | **Donati et al. 2023 — `2023MNRAS.525..455D`** |

Bibcodes `quoted` from `pl_bibcode_from_refname` / `st_bibcode_from_refname` in
`target_citation_refs.ecsv` (parsed from the ADS link inside the `refname`; there
is no `pl_bibcode` column —
`target_citation_ephemeris.provenance.json:12-20`).

`derived`: the stellar and planetary provenance split for planet e — planet
parameters from a 2025 paper, stellar parameters from a 2023 one. This is exactly
the mechanism that produces the three-way host disagreement in §2, and it is why
the `st_refname` column has to be read per planet and not per system.

**No ADS abstract was read.** The 2020 TESS discovery of b and the 2021
confirmation of c are **not** in the citation slice; their bibcodes are
deliberately absent rather than supplied from memory. That the adopted parameters
for b and c come from a 2024 paper is all these notes know.

---

## 7 · What is still unknown

1. **Which star.** Three mutually inconsistent stellar parameter sets in one
   system. §2. Unresolvable locally; the choice changes every derived radius by up
   to 14 %.
2. **The 4–11 % depth/duration deficit for b and c.** §5. Unexplained by grazing
   or by rounding, and unresolvable without per-column provenance.
3. **`pl_dens` disagrees with `pl_mass`/`pl_rade` by 6–9 % for b and c.** §5.
4. **d has no orbit geometry**: no $a$, no $T_\mathrm{eq}$, no depth, no duration,
   no epoch. Its mass is a TTV inference and its radius cannot be verified here.
5. **e is a 2025 entry.** `snapshot-dependent`: $P = 33.11$ d, $M_p = 21.1\,
   M_\oplus$, $R_p = 4.87\,R_\oplus$ (inferred) must be re-read from Donati et al.
   2025 before use.
6. **The debris disc is not in any local file.** `NOT IN LOCAL DATA`: no disc
   mass, radius, inclination or grain properties, although the disc is the reason
   this star's photometry needs special detrending.
7. **No activity indicators and no rotation period.** At 19 Myr the star is
   spot-dominated; no Hα, $S$-index, flare rate or $P_\mathrm{rot}$ is present.
8. **No AU Mic photometry, and no download path.** `lightkurve` is installed but
   nothing for this host has been downloaded; the depths above are quotations, and
   for this star a quoted depth without the detrending method is not reproducible.
   `scripts/fetch_tess.py:54` names only `TRAPPIST-1` and `L 98-59`, so **AU Mic —
   the photometrically easiest target in the set — is not in the TESS fetch
   allow-list.** (The one light curve in the workspace is TRAPPIST-1's:
   `../../data/photometry/tess/EVIDENCE.md`.)
9. **No radial-velocity time series.** `data/rv/` does not exist; e's 21.1
   $M_\oplus$ rests on a semi-amplitude nobody here has seen.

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

`numeric`, `shasum -a 256`. Rows used: `hostname == "AU Mic"` — 4 rows in
`exoplanets_pscomp.ecsv`, 4 in each slice, 2 (b, c) in
`transiting_confirmed.ecsv`. Snapshot mtime 2026-10-04T01:03:44+0200 for the
`pscomppars` file; the slices were written 2026-11-25T00:40:55+0100 with
`retrieved_utc` 2026-11-24T23:40:52Z
(`target_citation_ephemeris.provenance.json:4`). TAP query text:
`target_citation_ephemeris.provenance.json:26` and `:95`. Full table of input
hashes and mtimes: [`README.md`](README.md) §5.
