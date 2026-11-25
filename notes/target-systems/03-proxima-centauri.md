# Proxima Centauri

**4.244 light-years. M5.5 V. The nearest known planet-bearing star.** Two
radial-velocity planets, **no measured radius for either, no detected transit for
either**, and a host filed in the archive as `Proxima Cen` with `sy_snum = 3` —
the third member of the Alpha Centauri triple, with the companion separation
nowhere in the local data.

This system is already documented twice in this workspace
(`../settleable/01-alpha-centauri.md`, `../mission/orbiter-proxima-b.md`). This
note does not repeat those arguments; it records what the *target-system* input
files carry, and where they stop.

---

## 1 · Why this system is in the approved set

Named third in `.ua/agent-team-plan.json:6`. It is the only approved system inside
4.5 ly and the only one whose **companion geometry** is a live question: the
settleability filter's star-count rule rejected it for the wrong reason
(`../settleable/01-alpha-centauri.md:13-31`) because `sy_snum` is a count and not a
separation. Keeping it in the target set keeps that gap visible: a transit/panel
product that silently drops the nearest system because a count equals 3 would be
the same error twice.

It is also the set's extreme non-transit case — two RV planets, zero measured
radii, an epoch present for a planet that has never been seen in transit.

---

## 2 · The system

| quantity | value | provenance |
|---|---|---|
| archive row name | `Proxima Cen` | `quoted` `hostname`, 2 rows |
| RA / Dec (ICRS) | 217.3934657°, −62.6761821° = 14h29m34.43s, −62°40′34.3″ | `quoted` `ra`, `dec`; sexagesimal `derived`, `SkyCoord` |
| galactic | $l = 313.9260°$, $b = -1.9181°$ | `derived`, `SkyCoord.galactic` |
| distance | 1.30119 pc = **4.244 ly** | `quoted` `sy_dist`; ly `derived` at 3.261563777 ly/pc |
| parallax | 768.53 mas (0.7685″) | `derived`, $1/$`sy_dist`; **no error in any local file** |
| spectral type | M5.5 V | `quoted` `st_spectype` |
| $T_\mathrm{eff}$ | 2900 K | `quoted` `st_teff` |
| $M_\star$ | 0.1221 $M_\odot$ | `quoted` `st_mass` |
| $R_\star$ | 0.141 $R_\odot$ | `quoted` `st_rad` |
| $[\mathrm{Fe}/\mathrm{H}]$ | **masked** | `st_met` |
| $\log g$ | 5.16372 (cgs) | `quoted` `st_logg` |
| age | **masked** | `st_age` |
| $V$, $K$, Gaia | 11.01, 4.384, 8.95361 | `quoted` `sy_vmag`, `sy_kmag`, `sy_gaiamag` |
| number of stars | **3** | `quoted` `sy_snum` |

$|b| < 2°$ — the system sits essentially in the galactic plane, as a 4.2 ly M dwarf
must.

**The two masked fields are decisive for a habitability argument and both are
masked.** An M dwarf of unknown age and unknown metallicity cannot be scored on
activity-driven atmospheric loss from these files. Masked means masked: neither is
zero, and neither is "not measured yet" — the archive simply has no adopted value
on this row.

`sy_snum = 3` is a **count**. No separation, no orbital parameters for the AB pair,
and no astrometric solution for the triple are present in `exoplanets/data/`
(`derived`: the column sets of all four target input files and of
`data/stellar/host_stars.ecsv` contain no companion-separation or binary-orbit
column at all). The highest-value missing datum named at
`../settleable/01-alpha-centauri.md:193-198` is still missing.

---

## 3 · The planets

| planet | method | year | $P$ [d] | $R_p$ [$R_\oplus$] | $M_p$ [$M_\oplus$] | $a$ [AU] | $T_\mathrm{eq}$ [K] | $S_\mathrm{ins}$ | $\rho$ [g cm⁻³] | $\delta$ [%] | $\tau$ [h] |
|---|---|---|---|---|---|---|---|---|---|---|---|
| b | Radial Velocity | 2016 | 11.18465 | 1.02 | 1.055 | 0.04848 | 218.0 | 0.641 | 5.46 | **masked** | **masked** |
| d | Radial Velocity | **2025** | 5.12338 | 0.692 | 0.260 | 0.02881 | 282.0 | 1.814 | 4.31 | **masked** | **masked** |

`quoted` from `exoplanets_pscomp.ecsv`. Masked cells are `MaskedColumn` entries
and are **not** zero.

**Radius provenance: inferred / model-dependent, 0 / 2 measured.** Neither planet
has ever been seen in transit. `pl_rade` is an adopted mass–radius value;
`pl_dens` inherits it and is therefore not an independent constraint either. **A
figure that plots these two radii beside TESS-measured radii without a marker is
mixing a measurement with an assumption.**

Discovery, `quoted` from `discoverymethod`/`disc_year`/`disc_facility`/`disc_pubdate`:

| planet | method | year | facility | `disc_pubdate` |
|---|---|---|---|---|
| b | Radial Velocity | 2016 | European Southern Observatory | 2016-08 |
| d | Radial Velocity | **2025** | La Silla Observatory | 2025-08 |

---

## 4 · Ephemeris

| planet | $P \pm \sigma_P$ [d] | $T_0$ (BJD−2 450 000) | $\sigma_{T_0}$ [d] | $e$ | $b_\mathrm{imp}$ |
|---|---|---|---|---|---|
| b | 11.18465 ± 0.00053 | 457897.9 | +0.3 / −0.2 | 0.0 | **absent** |
| d | 5.12338 ± 0.00035 | **absent** | **absent** | 0.0 | **absent** |

`quoted` from `target_citation_ephemeris.ecsv`. Eccentricity is 0.0 for both with
**no uncertainty** — circular is an adopted assumption here, not a measurement
(the same point is made at `../settleable/01-alpha-centauri.md:183-187`).

**d's epoch is masked in both slices.** `target_citation_ephemeris.ecsv` and
`target_citation_refs.ecsv` both return an empty `pl_tranmid` and empty
`pl_tranmiderr1/2` for d, so neither file can supply one and the pair is not a
fallback for the other. b's epoch is the only epoch this system has.

**`T_0` for b is not a transit ephemeris.** The planet has no measured depth and no
measured duration, and it is absent from `transiting_confirmed.ecsv` (verified: 0
rows for this host). The local files do not say what this epoch is — a conjunction
time from the RV fit, or archive bookkeeping. **Do not phase-fold photometry on
it.**

Timing extrapolation, `derived` after $N = 10\,\mathrm{yr}/P$ cycles. The table
gives the **period term alone**, $N\,\sigma_P$:

| planet | $N$ in 10 yr | $N\,\sigma_P$ [min] |
|---|---|---|
| b | 327 | 249 |
| d | 713 | 359 |

**b's epoch error dominates it.** $\sigma_{T_0} = +0.3/-0.2$ d (432 / 288 min),
so with $\sigma_T = \sqrt{(N\sigma_P)^2 + \sigma_{T_0}^2}$ the decade window is
**499 min (+0.3 d) or 381 min (−0.2 d)**, not 249 min. d has no epoch, so its
359 min stands.

Both are **hours**, not minutes. The ephemeris is adequate for a radial-velocity
campaign and useless for predicting an ingress.

---

## 5 · Transit prospects — `derived`, not observed

No transit exists in `data/transits/transiting_confirmed.ecsv` for either planet.
That is a non-detection, not a proof that the orbits are non-transiting: a
near-90° inclination is possible and has simply not been demonstrated. What can be
computed from the quoted values, **under the assumption that the inferred radii are
correct**, is:

$$
\delta = \left(\frac{R_p}{R_\star}\right)^2,
\qquad
T_{14} = \frac{P}{\pi}\,\frac{R_\star}{a},
\qquad R_\oplus = 0.009168\,R_\odot .
$$

| planet | $R_p/R_\star$ | $\delta$ [%] | $T_{14}$ [h] |
|---|---|---|---|
| Proxima Cen b | 0.0663 | **0.440** | 1.156 |
| Proxima Cen d | 0.0450 | 0.203 | 0.891 |

Central crossing, uniform brightness, circular orbit, and — the part that matters —
**a radius that is itself inferred**. A 0.44 % signal on $V = 11.01$ is an ordinary
TESS-class measurement; that it has not been made from these files is the whole
statement. This is a prediction conditional on a model radius, not a result.

---

## 6 · Citations carried by the local slice

| what | reference | bibcode |
|---|---|---|
| `pl_refname`, b and d | Suárez Mascareño et al. 2025 | `2025A&A...700A..11M` |
| `st_refname`, b and d | Suárez Mascareño et al. 2025 | `2025A&A...700A..11M` |

Bibcodes `quoted` from `pl_bibcode_from_refname` / `st_bibcode_from_refname` in
`target_citation_refs.ecsv` (parsed from the ADS link inside the `refname`; there
is no `pl_bibcode` column —
`target_citation_ephemeris.provenance.json:12-20`).

**Both planets, including b, take their adopted parameters from a 2025 paper.**
"2016" in §3 is when b was announced, not where the numbers come from. The whole
parameter set for this system is therefore **snapshot-dependent** until Suárez
Mascareño et al. 2025 is read.

**No ADS abstract was read.** The 2016 ESO discovery paper of b is **not** in
the citation slice; its bibcode is deliberately absent rather than supplied from
memory. `../settleable/01-alpha-centauri.md:140` cites it — that citation is not
traceable to the files in this directory.

---

## 7 · What is still unknown

1. **The AB–Proxima separation.** `NOT IN LOCAL DATA`. Still the single
   highest-value missing datum for this system; it decides whether the star-count
   rule's rejection was right for the wrong reason or wrong outright.
2. **No measured radius for either planet.** §3. Every radius, density and
   predicted depth above inherits a model.
3. **No detected transit**, hence no measured inclination and no measured impact
   parameter. §5 gives a prediction, not a constraint.
4. **`T_0` for b is unexplained.** §4. Its provenance inside the archive is not
   stated in any local file.
5. **No epoch at all for d** — masked in both slices, §4 — and d is a 2025 entry:
   `snapshot-dependent`.
6. **Metallicity and age both masked.** No isochrone, no activity age, no flare
   history.
7. **No radial-velocity time series.** `data/rv/` does not exist; $1.055\,M_\oplus$
   rests on a semi-amplitude nobody here has seen, and on a stellar mass that
   enters cubed.
8. **No activity indicators** (Hα, $S$-index, flare rate) for the most active-
   relevant M dwarf in the set.
9. **`host_stars.ecsv` holds 3 rows for this host**, with $T_\mathrm{eff}$
   3295.5 K and $R_\star$ 0.1537–0.154 on the 1–2 unmasked cells — i.e. it does
   not reproduce the `pscomppars` row (2900 K, 0.141 $R_\odot$) and every one of
   its $[\mathrm{Fe}/\mathrm{H}]$ and age cells is masked. The `pscomppars` values
   are used here; the disagreement is a reference difference, not an error bar.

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

`numeric`, `shasum -a 256`. Rows used: `hostname == "Proxima Cen"` — 2 rows in
`exoplanets_pscomp.ecsv`, 2 in each slice, 0 in `transiting_confirmed.ecsv`.
Snapshot mtime 2026-10-04T01:03:44+0200 for the `pscomppars` file; the slices were
written 2026-11-25T00:40:55+0100 with `retrieved_utc` 2026-11-24T23:40:52Z
(`target_citation_ephemeris.provenance.json:4`). TAP query text:
`target_citation_ephemeris.provenance.json:26` and `:95`. Full table of input
hashes and mtimes: [`README.md`](README.md) §5.
