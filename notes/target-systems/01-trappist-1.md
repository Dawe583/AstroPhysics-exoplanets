# TRAPPIST-1

**40.54 light-years. M8.0 V. Seven transiting planets, all seven with a measured
radius, depth, duration and epoch.** The only system of the five where the local
snapshot is internally complete: no critical field is masked, and the seven rows
agree with each other to better than 0.2 % (§5).

It is also, at $V = 17.02$, the faintest host in the set — the flagship transit
architecture is the hardest one to observe from the ground.

---

## 1 · Why this system is in the approved set

Named first in `.ua/agent-team-plan.json:4`. The research brief recommends it as
the **first panel target** (`.ua/target-system-research-brief.md:324-329`) for one
verifiable reason and not for prestige: 7/7 planets carry `pl_tranmid`,
`pl_trandur` and `pl_trandep` in `exoplanets_pscomp.ecsv`, the host columns are
identical on all seven rows, and nothing decisive is masked. It is the only one of
the five that satisfies all three conditions. Its name is also already in the
TESS fetch allow-list (`scripts/fetch_tess.py:54`, asserted at
`tests/test_tess_download.py:139-140`).

40.5 ly is outside the 30 ly settleability filter of `../habitable-30ly.md`; this
system is here for transit physics, not for habitability scoring.

---

## 2 · The system

| quantity | value | provenance |
|---|---|---|
| archive row name | `TRAPPIST-1` | `quoted` `hostname`, 7 rows |
| RA / Dec (ICRS) | 346.6263919°, −5.0434618° = 23h06m30.33s, −05°02′36.5″ | `quoted` `ra`, `dec`; sexagesimal `derived`, `SkyCoord` |
| galactic | $l = 69.7152°$, $b = -56.6489°$ | `derived`, `SkyCoord.galactic` |
| distance | 12.42989 pc = **40.541 ly** | `quoted` `sy_dist`; ly `derived` at 3.261563777 ly/pc |
| parallax | 80.45 mas (0.08045″) | `derived`, $1/$`sy_dist`; **no error in any local file** |
| spectral type | M8.0 V | `quoted` `st_spectype` |
| $T_\mathrm{eff}$ | 2566 K | `quoted` `st_teff` |
| $M_\star$ | 0.0898 $M_\odot$ | `quoted` `st_mass` |
| $R_\star$ | 0.1192 $R_\odot$ | `quoted` `st_rad` |
| $[\mathrm{Fe}/\mathrm{H}]$ | +0.052 dex | `quoted` `st_met` |
| $\log g$ | 5.2396 (cgs) | `quoted` `st_logg` |
| age | 7.6 Gyr | `quoted` `st_age` |
| $V$, $K$, Gaia | 17.02, 10.296, 15.6451 | `quoted` `sy_vmag`, `sy_kmag`, `sy_gaiamag` |
| number of stars | 1 | `quoted` `sy_snum` |

All seven rows carry identical host values (`cross-check`: column-wise equality
across the seven `pscomppars` rows). That is unusual in this set — see AU Mic.

---

## 3 · The planets

| planet | $P$ [d] | $R_p$ [$R_\oplus$] | $M_p$ [$M_\oplus$] | $a$ [AU] | $T_\mathrm{eq}$ [K] | $S_\mathrm{ins}$ | $\rho$ [g cm⁻³] | $\delta$ [%] | $\tau$ [h] |
|---|---|---|---|---|---|---|---|---|---|
| b | 1.510826 | 1.116 | 1.374 | 0.01154 | 397.6 | 4.153 | 5.442 | 0.7378 | 0.601 |
| c | 2.421937 | 1.097 | 1.308 | 0.01580 | 339.7 | 2.214 | 5.464 | 0.7123 | 0.7005 |
| d | 4.049219 | 0.788 | 0.388 | 0.02227 | 286.2 | 1.115 | 4.367 | 0.3676 | 0.8145 |
| e | 6.101013 | 0.920 | 0.692 | 0.02925 | 249.7 | 0.646 | 4.902 | 0.5012 | 0.9293 |
| f | 9.207540 | 1.045 | 1.039 | 0.03849 | 217.7 | 0.373 | 5.023 | 0.6465 | 1.048 |
| g | 12.352446 | 1.129 | 1.321 | 0.04683 | 197.3 | 0.252 | 5.056 | 0.7555 | 1.137 |
| h | 18.772866 | 0.755 | 0.326 | 0.06189 | 171.7 | 0.144 | 4.163 | 0.3375 | 1.269 |

All values `quoted` from `exoplanets_pscomp.ecsv` (`pl_orbper`, `pl_rade`,
`pl_bmasse`, `pl_orbsmax`, `pl_eqt`, `pl_insol`, `pl_dens`, `pl_trandep`,
`pl_trandur`).

**Radius provenance: measured, 7/7.** Every planet is seen in transit, so
`pl_rade` is a depth inversion, not a mass–radius guess. **The masses are of
unknown provenance locally**: `pl_bmasse` is quoted with no uncertainty and no
statement of which measurements enter it. Whether the adopted masses are RV,
transit-timing, or a joint fit is `NOT IN LOCAL DATA` — the archive carries a
reference, not a method.

$T_\mathrm{eq}$ is quoted under the archive's $A = 0$ convention; no albedo is
inferred here (see `../gj-486.md:49-63`).

Discovery, `quoted` from `discoverymethod`/`disc_year`/`disc_facility`:

| planets | method | year | facility | `disc_pubdate` |
|---|---|---|---|---|
| b, c, d | Transit | 2016 | La Silla Observatory | 2016-05 |
| e, f, g, h | Transit | 2017 | Multiple Observatories | 2017-02 |

---

## 4 · Ephemeris — every error is present, and one term dominates

From `target_citation_refs.ecsv` (the archive's `ps` default solution) and
`target_citation_ephemeris.ecsv`:

| planet | $P \pm \sigma_P$ [d] | $T_0$ (BJD−2 450 000) | $\sigma_{T_0}$ [d] | $e$ | $b_\mathrm{imp}$ |
|---|---|---|---|---|---|
| b | 1.510826 ± 0.000006 | 457322.514193 | ± 0.000003 | 0.00622 | 0.095 |
| c | 2.421937 ± 0.000018 | 457282.8113871 | ± 0.0000038 | 0.00654 | 0.109 |
| d | 4.049219 ± 0.000026 | 457670.1463014 | ± 0.0000184 | 0.00837 | 0.063 |
| e | 6.101013 ± 0.000035 | 457660.3676621 | ± 0.0000143 | 0.00510 | 0.191 |
| f | 9.207540 ± 0.000032 | 457671.3737299 | ± 0.0000157 | 0.01007 | 0.312 |
| g | 12.352446 ± 0.000054 | 457665.3628439 | ± 0.0000206 | 0.00208 | 0.379 |
| h | 18.772866 ± 0.000214 | 457662.5741486 | ± 0.0000913 | 0.00567 | 0.378 |

All three ephemeris quantities are `quoted` from `target_citation_ephemeris.ecsv`
(`pscomppars`): period and its symmetric errors, epoch from `pl_tranmid`, and
**$\sigma_{T_0}$ from `pl_tranmiderr1`/`pl_tranmiderr2`**, present for all seven
planets and mirroring each other in sign. $\sigma_{T_0}$ runs from 0.26 s (b) to
7.9 s (h).

**The `ps` default solution is the file that lacks the epoch, not this one.** In
`target_citation_refs.ecsv` the `pl_tranmid` and both error columns are masked for
all seven planets (`cross-check`: masked there, populated in
`target_citation_ephemeris.ecsv`; the two files do not disagree about a number,
only about whether there is one). That slice is used here only for references.
$e$ is `quoted` with **no uncertainty**; no `pl_orbeccenerr1/2` was requested or
returned.

**The consequence for planning, `derived`.** After $N = 10\,\mathrm{yr}/P$
cycles the extrapolated timing uncertainty is
$\sigma_T = \sqrt{(N\,\sigma_P)^2 + \sigma_{T_0}^2}$:

| planet | $N$ in 10 yr | $\sigma_T$ [min] | period term alone [min] |
|---|---|---|---|
| b | 2418 | 20.9 | 20.9 |
| c | 1508 | 39.1 | 39.1 |
| d | 902 | 33.8 | 33.8 |
| e | 599 | 30.2 | 30.2 |
| f | 397 | 18.3 | 18.3 |
| g | 296 | 23.0 | 23.0 |
| h | 195 | 60.0 | 60.0 |

So a transit window extrapolated a decade past the reference epoch is uncertain by
**~20–60 minutes**, and that is **entirely the period term**: $\sigma_{T_0}$ is at
most 7.9 s, under 0.5 % of it. The epoch error is not the missing term. What no
local file constrains is any drift a linear ephemeris does not model —
transit-timing variations between the seven planets, or activity-induced timing
noise. This is enough to plan a night, not enough to predict a single 10-minute
ingress.

---

## 5 · Cross-checks against the quoted values

Two independent tests of internal consistency, `cross-check`.

With $k = R_p/R_\star$, the central-chord duration for a circular orbit is

$$
T_{14} = \frac{P}{\pi}\arcsin\!\left[\frac{R_\star}{a}\sqrt{(1+k)^2 - b_\mathrm{imp}^2}\right],
\qquad
\delta = k^2 .
$$

| planet | $\delta$ quoted | $k^2$ [%] | ratio | $\tau$ quoted [h] | $T_{14}$ [h] | ratio |
|---|---|---|---|---|---|---|
| b | 0.7378 | 0.7368 | 1.0014 | 0.601 | 0.600 | 1.0017 |
| c | 0.7123 | 0.7119 | 1.0006 | 0.7005 | 0.701 | 1.0000 |
| d | 0.3676 | 0.3673 | 1.0008 | 0.8145 | 0.815 | 0.9990 |
| e | 0.5012 | 0.5007 | 1.0010 | 0.9293 | 0.931 | 0.9985 |
| f | 0.6465 | 0.6460 | 1.0008 | 1.048 | 1.048 | 1.0001 |
| g | 0.7555 | 0.7540 | 1.0020 | 1.137 | 1.138 | 0.9993 |
| h | 0.3375 | 0.3372 | 1.0009 | 1.269 | 1.269 | 0.9996 |

$R_\oplus/R_\odot = 0.009168$, $R_\odot = 0.00465047$ AU, $i = 90°$. **All seven
planets agree to ≤ 0.2 % on both quantities.** This is the strongest internal
consistency check available in the workspace and it is what makes TRAPPIST-1 the
right first panel target: a figure built from these rows cannot be wrong about
which planet is bigger.

---

## 6 · Citations carried by the local slice

| what | reference | bibcode |
|---|---|---|
| `pl_refname`, all 7 planets | Agol et al. 2021 | `2021PSJ.....2....1A` |
| `st_refname`, all 7 planets | Agol et al. 2021 | `2021PSJ.....2....1A` |

Bibcodes `quoted` from `pl_bibcode_from_refname` / `st_bibcode_from_refname` in
`target_citation_refs.ecsv`, which the fetching workstream parsed out of the ADS
link inside the `refname` (there is no `pl_bibcode` column —
`target_citation_ephemeris.provenance.json:12-20`).

**No ADS abstract was read.** The archive adopted Agol et al. 2021 as the source
of both the planetary and the stellar parameters; that is all these notes know
about that paper. The 2016 and 2017 discovery papers named in
`disc_year`/`disc_facility` are **not** in the citation slice — their bibcodes are
deliberately absent here rather than supplied from memory.

---

## 7 · What is still unknown

1. **The epoch error is small, and the epoch is absent from one of the two
   slices.** $\sigma_{T_0}$ exists (0.26–7.9 s, §4) and is negligible against the
   period term; the `ps` default solution in `target_citation_refs.ecsv` masks
   `pl_tranmid` for all seven, so a pipeline reading epochs from that file gets
   none. What is unmeasured is any non-linear drift (§4).
2. **TRAPPIST-1 is missing from `transiting_confirmed.ecsv`.** 0 of 3 354 rows,
   although all seven planets carry `pl_trandur` in `pscomppars`. The cause is the
   **distance** half of the filter at `../../src/fetch.py:81`
   (`pl_trandur IS NOT NULL AND sy_dist IS NOT NULL`): the `ps` default rows carry
   `pl_trandur` (0.601–1.269 d) for all seven but mask `sy_dist` for all seven, so
   the row is dropped. Verified by the TAP probe quoted in
   [`README.md`](README.md) §4a — it is not a missing-duration problem. Any code
   path that takes "transiting confirmed" from that file silently loses the best
   transiting system in the workspace.
3. **No mass or density uncertainty.** `pl_bmasse`, `pl_dens` are point values.
4. **No activity metric.** Flares and spot crossings are the dominant systematic
   for this star, and no flare rate, Hα index or rotation period is in any local
   file. $V = 17.02$ makes ground-based photometry marginal, so this matters.
5. **Sector coverage is one sector, now on disk.** Sector 70 SPOC 20 s photometry
   was downloaded and verified: `../../data/photometry/tess/EVIDENCE.md`
   (sha256 `c4b09aa5…bcbf60`, 103 014 cadences). That is MAST's whole SPOC
   offering for this target, not a filter applied here; a multi-sector coverage
   list is still `NOT IN LOCAL DATA`.
6. **One light curve, no transit measurement.** The file in item 5 is a real
   archive product on disk, but no transit has been fitted to it here, so every
   depth in §3 is still a quotation of a published fit. Nothing in the workspace
   measures a TRAPPIST-1 transit.
7. **Host parameters are the archive's adopted values, not a measurement here.**
   `host_stars.ecsv` holds 10 rows for this host with $T_\mathrm{eff}$ spanning
   2520–5780 K (the 5780 K row is a solar-type reference), so the spread is a
   reference artifact and not a physical uncertainty. The 2566 K above is the
   `pscomppars` row; **an average over `host_stars` would be meaningless.**
8. **No atmospheric, magnetic or surface information.** JWST-era results are not
   in these files.

---

## 8 · Reproducibility

Read locally with `astropy.table.Table.read` and `SkyCoord`; **no network call was
made for any value in this note.** The one exception is the TAP probe that names
the root cause of item §7.2, quoted at [`README.md`](README.md) §4a.

```
data/transits/exoplanets_pscomp.ecsv         9303ab56c2a8245f6393b5f405ae25b25e4ff21a520a274be7a4ed9a19de51e2
data/transits/target_citation_ephemeris.ecsv 35b4f6c2a76a12be91b05f22fbb3f3f1d7c7f68df3b4dcb0ddc4a17c45cc8273
data/transits/target_citation_refs.ecsv      488c43365161334228ebb2c311f7e19ebe924adcea2be0ecc24401b49c7a7d8f
data/transits/transiting_confirmed.ecsv      4847398a9c625d2553c677fee2888c0251e1bda5da23fe599b5123cd680b6d87
```

`numeric`, `shasum -a 256`. Rows used: `exoplanets_pscomp.ecsv` where
`hostname == "TRAPPIST-1"` (7 rows); `target_citation_refs.ecsv` /
`target_citation_ephemeris.ecsv` where `hostname == "TRAPPIST-1"` (7 rows each).
Snapshot mtime 2026-10-04T01:03:44+0200 for the `pscomppars` file; the two slices
were written 2026-11-25T00:40:55+0100 with `retrieved_utc`
2026-11-24T23:40:52Z recorded at
`target_citation_ephemeris.provenance.json:4`. TAP query text for the slices:
`target_citation_ephemeris.provenance.json:26` and `:95`. Full table of input
hashes and mtimes: [`README.md`](README.md) §5.
