# Target systems

The five systems approved in `.ua/agent-team-plan.json:3-9` for the transit/panel
work, documented one note each. **22 planets in total** — the same 22 rows the
citation slice returned (`data/transits/target_citation_ephemeris.provenance.json:28`
reports `rows: 22`, and its per-host counts 7/5/2/4/4 match the local snapshot).

| note | archive `hostname` | $d$ [pc] | $d$ [ly] | type | planets | radii from a transit | disc years |
|---|---|---|---|---|---|---|---|
| [`01-trappist-1.md`](01-trappist-1.md) | `TRAPPIST-1` | 12.42989 | 40.541 | M8.0 V | 7 | **7 / 7** | 2016, 2017 |
| [`02-l-98-59.md`](02-l-98-59.md) | `L 98-59` | 10.61940 | 34.636 | M3 V | 5 | 3 / 5 (d flagged) | 2019, 2021, 2025 |
| [`03-proxima-centauri.md`](03-proxima-centauri.md) | `Proxima Cen` | 1.30119 | 4.244 | M5.5 V | 2 | 0 / 2 | 2016, 2025 |
| [`04-barnards-star.md`](04-barnards-star.md) | `Barnard's star` | 1.82655 | 5.957 | M3.5-4 V | 4 | 0 / 4 | 2024, 2025 |
| [`05-au-mic.md`](05-au-mic.md) | `AU Mic` | 9.72210 | 31.709 | M1 V | 4 | 2 / 4 | 2020, 2021, 2023, 2025 |

Distances `quoted` from `sy_dist`; light-years `derived` at 3.261563777 ly/pc.
The set is deliberately not homogeneous: one complete transit architecture
(TRAPPIST-1), one transit-plus-RV contrast case (L 98-59), and three systems whose
planets are mostly *not* measured in radius (Proxima Cen, Barnard's star, AU Mic
d/e). That asymmetry is the point of the set and every note states it.

---

## 1 · Provenance labels

Same convention as `../settleable/01-alpha-centauri.md:36-49` and
`../habitable-30ly.md:8-9`.

| label | meaning |
|---|---|
| `quoted` | a cell in a named local file, with the column name |
| `derived` | arithmetic on `quoted` cells, with the formula written out |
| `cross-check` | two `quoted` columns tested against each other; the residual is given |
| `numeric` | a value read from a tool's output rather than a file cell (e.g. `stat`, `shasum`) |
| `NOT IN LOCAL DATA` | must be fetched or read from a primary source |
| **masked** | the cell is a `MaskedColumn` entry. It is *not* zero and is never printed as a number |

Astropy hands masked cells to `float()` as garbage or raises, depending on the
path; every masked field in these notes is written as **masked** on purpose.

## 2 · Rules these notes follow

1. **Snapshot rule.** Every "this system has $N$ planets" is true of
   `exoplanets_pscomp.ecsv` as written on 2026-10-04 01:03:44 +0200, not of the
   archive today. Planets discovered in 2024–2025 are additionally marked
   `snapshot-dependent` inline, because the citation slice that names their
   reference has been read but **no paper has been read**.
2. **Host parameters come from `pscomppars` rows only**, never from
   `data/stellar/host_stars.ecsv`. That file is one row per *reference*, not per
   host — see §4.
3. **Radius provenance is stated per planet.** A radius measured from a transit
   depth and a radius inferred from a mass–radius relation are not the same
   quantity and are marked separately.
4. **A citation is written only if its bibcode is extracted in
   `target_citation_refs.ecsv`.** Where a system's obvious discovery paper is not
   in that slice, the note says so and does not supply the bibcode from memory.
   No ADS abstract was read while writing any note here.
5. **A `pl_tranmid` value is not a transit ephemeris** unless the planet is
   actually seen to transit. L 98-59 e/f, Proxima Cen b, Barnard b and AU Mic e
   carry one anyway; each note flags it.
6. **$T_\mathrm{eq}$ is quoted, never re-derived into an albedo.** The workspace
   already documents that the bare $A=0$ value does not reproduce `pl_eqt` to
   better than a stellar-parameter offset (`../gj-486.md:49-63`,
   `../settleable/01-alpha-centauri.md:156-182`).

## 3 · What is in the citation slice, and what is not

`target_citation_refs.ecsv` carries, per planet, the archive's default solution
(`default_flag = 1`), the discovery publication month (`disc_pubdate`), period
with errors (asymmetric only for AU Mic c), and — where that solution has one —
the transit epoch with its errors (asymmetric for AU Mic b/c and Proxima Cen b).
The `ps` default rows **mask** `pl_tranmid` for all seven TRAPPIST-1 planets,
Barnard b/c/d/e, AU Mic d, and Proxima Cen b/d. `pscomppars` supplies those
epochs and their errors (`01-trappist-1.md` §4); Proxima Cen d's epoch is masked
in **both** slices, so that file pair is not a fallback for a missing epoch. Both
slices also carry eccentricity and impact parameter, and the ADS links behind
`pl_refname` / `st_refname`.

Two facts about that slice matter for reading the notes:

- **There is no `pl_bibcode` column in this archive deployment.** The probe
  recorded at `target_citation_ephemeris.provenance.json:12-20` returned HTTP 400,
  `ORA-00904: 'PL_BIBCODE': invalid identifier`. The bibcodes in
  `pl_bibcode_from_refname` / `st_bibcode_from_refname` are therefore **parsed out
  of the ADS link inside `pl_refname`/`st_refname`**, not read from a bibcode
  column. They name the reference the archive adopted, which is not always the
  discovery paper — see L 98-59 and Proxima Cen.
- **No eccentricity uncertainty was requested or returned.** `pl_orbeccen` is a
  point value in these files; `pl_orbeccenerr1/2` are absent.

## 4 · Data hazards, verified against the files

| hazard | evidence |
|---|---|
| `host_stars.ecsv` is one row per reference | 20 000 rows / 4 808 distinct `hostname`. TRAPPIST-1 has 10 rows, `st_teff` 2520–5780 K over 7 unmasked cells; AU Mic 19 rows, 3540–3992.36 K; L 98-59 12 rows, 3367–3786 K; Proxima Cen 3 rows; Barnard's star 1 row with **every stellar parameter column masked** (`st_spectype` empty, only `sy_snum`, `sy_dist`, `ra`, `dec` usable). `numeric`, astropy |
| TRAPPIST-1 is absent from `transiting_confirmed.ecsv` | 0 of 3 354 rows. The filter is `../../src/fetch.py:81`: `default_flag = 1 AND pl_trandur IS NOT NULL AND sy_dist IS NOT NULL`. The `ps` default rows **do** carry `pl_trandur` for all seven (0.601–1.269 d) but **mask `sy_dist`** for all seven, so the distance half of the filter drops the flagship transiting system. `numeric`, TAP probe §4a — not `pl_trandur`. |
| `pl_rade_2` is a duplicate column | identical to `pl_rade` on all 6 375 rows (0 differing, 50 masked in both). Artifact of `../../src/fetch.py:66-67`, which selects `pl_rade` twice. Ignore it. |
| host parameters differ *between planets of one system* | AU Mic b/c carry $T_\mathrm{eff}$ 3540 K, $R_\star$ 0.862, age 0.019 Gyr; AU Mic d carries 3678 K / 0.744 / 0.0201; AU Mic e carries 3665 K / 0.82 / 0.0185. Each row quotes its own reference's star. Pick a row and say which. |
| `sy_dist` has no error and mixed provenance | one point value per host, no error column in the snapshot; the underlying parallax is `NOT IN LOCAL DATA` |
| the existing `settleable/` notes print $1/$`sy_dist` as "mas" | the value is arcseconds: `../settleable/01-alpha-centauri.md:45` says 0.7685 "mas" for 1.30119 pc, which is 0.7685 **arcsec** = 768.5 mas. Off by 1000. These notes print mas. |

### 4a · The one network probe behind §4

The TRAPPIST-1 row in the table above cannot be settled from the local files: the
citation slices do not select `sy_dist` or `pl_trandur` from `ps`. It was checked
against the archive once, on 2026-11-25, with exactly this query:

```sql
SELECT pl_name, sy_dist, pl_trandur, pl_tranmid
FROM ps
WHERE default_flag = 1 AND hostname = 'TRAPPIST-1'
ORDER BY pl_name
```

`numeric`, returned CSV: seven rows, `pl_trandur` = 0.6010 / 0.7005 / 0.8145 /
0.9293 / 1.0480 / 1.1370 / 1.2690 d, `sy_dist` **empty on all seven**,
`pl_tranmid` empty on all seven. Re-running the same query is the check; no value
in these notes other than this root cause came from the network.

## 5 · Reproducibility

Every value in these notes came from these four files, read locally with
`astropy.table.Table.read`; coordinates and galactic $(l,b)$ from
`astropy.coordinates.SkyCoord`. **No network call was made for any quoted value.**
The single exception is the TAP probe in §4a, which exists only to name the root
cause of one absence and is marked `numeric` there.

```
data/transits/exoplanets_pscomp.ecsv         9303ab56c2a8245f6393b5f405ae25b25e4ff21a520a274be7a4ed9a19de51e2
data/transits/target_citation_ephemeris.ecsv 35b4f6c2a76a12be91b05f22fbb3f3f1d7c7f68df3b4dcb0ddc4a17c45cc8273
data/transits/target_citation_refs.ecsv      488c43365161334228ebb2c311f7e19ebe924adcea2be0ecc24401b49c7a7d8f
data/transits/transiting_confirmed.ecsv      4847398a9c625d2553c677fee2888c0251e1bda5da23fe599b5123cd680b6d87
```

`numeric`, `shasum -a 256`. mtimes (`numeric`, `stat`):

| file | mtime (local) | rows |
|---|---|---|
| `exoplanets_pscomp.ecsv` | 2026-10-04T01:03:44+0200 | 6 375 planets, 31 columns |
| `target_citation_ephemeris.ecsv` | 2026-11-25T00:40:55+0100 | 22 |
| `target_citation_refs.ecsv` | 2026-11-25T00:40:55+0100 | 22 |
| `transiting_confirmed.ecsv` | 2026-10-04T01:03:47+0200 | 3 354 |

Both slice hashes match the values recorded by the fetching workstream at
`target_citation_ephemeris.provenance.json:89` and `:168`, and the file mtimes
(2026-11-24T23:40:55Z) fall three seconds after its `retrieved_utc`
(2026-11-24T23:40:52Z). `cross-check`: the provenance record describes the files
that are actually on disk.

The TAP queries behind the two slices are quoted verbatim at
`target_citation_ephemeris.provenance.json:26` and `:95` (endpoint
`https://exoplanetarchive.ipac.caltech.edu/TAP/sync`, tables `pscomppars` and
`ps`). The `pscomppars` snapshot's own query is `../../src/fetch.py:64-72` and the
`transiting_confirmed` query is `../../src/fetch.py:77-82`.

## 6 · What is still missing

1. **No paper has been read.** Every citation in these notes is an
   archive-adopted reference name and bibcode. The abstract, the fit and the
   systematics of that paper are unread, so no note claims what a paper says —
   only what the archive adopted. This is the single largest gap.
2. **No radial-velocity time series.** `data/rv/` does not exist in this
   workspace. Every RV mass rests on a semi-amplitude nobody here has seen.
3. **No activity indicators** (Hα, $S$-index, flare rate) for any of the five,
   although four of the five are M dwarfs whose masses and transit depths are
   both activity-sensitive.
4. **Photometry for one system, and no transit measurement from it.** TRAPPIST-1
   has a verified SPOC Sector 70 light curve on disk
   (`../../data/photometry/tess/EVIDENCE.md`, `TRAPPIST-1.fits` plus its
   `TRAPPIST-1.json` sidecar); L 98-59, Proxima Cen, Barnard's star and AU Mic
   have none. No transit has been fitted to that file, so every depth in these
   notes is still a quotation of a published fit, not a measurement made here.
5. **No companion separations.** `sy_snum = 3` for Proxima Cen is a count with no
   geometry — the same gap `../settleable/01-alpha-centauri.md:193-198` already
   names as its highest-value missing datum.
6. **Only two of the five are in the TESS fetch allow-list.** `scripts/fetch_tess.py:54`
   carries `TARGETS = ("TRAPPIST-1", "L 98-59")`; Proxima Cen, Barnard's star and
   AU Mic are not in it. The first two panel targets and the data pipeline agree;
   the other three have no download path yet.
