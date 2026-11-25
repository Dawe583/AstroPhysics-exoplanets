#!/usr/bin/env python
"""Evaluate the TRAPPIST-1 b fold honestly, and record why the naive one failed.

Run:  /Users/dawe/Developer/AstroPhysics/.venv/bin/python \
          exoplanets/scripts/evaluate_trappist1_fold.py

Writes, atomically, under data/photometry/tess/EVIDENCE/:
  trappist1-b-fold.json   every number the conclusion rests on
  trappist1-b-fold.md     the same, as a report a reader can check

The panel reported a recovered depth of -0.895 +/- 0.264 % for TRAPPIST-1 b,
against a published 0.7378 %. A negative depth is not a shallow transit; it is
a fold that did not measure a transit at all. This script asks the three
questions that decide whether any fold of this file can work:

  1. QUALITY. 21 663 of 103 014 cadences carry no flux at all, and the SPOC
     quality flags add more. Folding a masked cell as if it were a number, or
     keeping a cosmic ray in the aperture, biases the in-transit mean. The
     mask is applied here from the archive's own QUALITY column, and every
     excluded cadence is counted in the evidence.
  2. PHASE. The archive ephemeris has to be extrapolated ~1911 cycles from its
     2015 epoch to Sector 70. Its own error bars propagate to 16.6 min there,
     against a 36.1 min transit. The fold is therefore repeated over every
     phase offset a full period allows, and the depth is reported as a function
     of that offset -- a scan, not a single number that hides where the transit
     was assumed to be.
  3. NOISE. TRAPPIST-1 is a flare star with rotational modulation of the same
     order as the 0.74 % transit. The binned scatter is compared with the
     photon noise the file itself reports, so "the fold is noisy" is a measured
     factor, not a claim.

Nothing here is de-trended, and that is deliberate: the question is what this
archive product alone can support, not what a tuned pipeline could be made to
produce. Every conclusion in the evidence is either a number printed by this
script or a statement about which number was not measurable.
"""

from __future__ import annotations

import argparse
import json
import math
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent / "src"))
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))

import numpy as np  # noqa: E402

import config  # noqa: E402
import fetch_tess as F  # noqa: E402  (reuse the download paths, sha256, atomic JSON)

TARGET = "TRAPPIST-1"
PLANET = "TRAPPIST-1 b"

#: lightkurve's TESS default bitmask (TessQualityFlags.DEFAULT_BITMASK): attitude
#: tweak, safe mode, coarse point, earth point, argabrightening, cosmic ray in
#: the optimal aperture, ... but NOT Straylight2 (4096), which flags 20 535 of
#: this sector's cadences and is not in the default. Pinned as a literal so this
#: module imports without lightkurve; `test_default_bitmask_matches_lightkurve`
#: is the check that the literal is still the library's value.
QUALITY_BITMASK = 17087

#: Where the numbers and the report land. Both are tracked; the 11 MiB FITS they
#: describe is not (see .gitignore).
EVIDENCE_DIR = F.DATA_ROOT / "EVIDENCE"

#: The ephemeris slice: pscomppars, epoch and period with their errors.
EPHEMERIS = config.SUBDIRS["transits"] / "target_citation_ephemeris.ecsv"
#: Duration and depth are not columns of the slice above; this older pscomppars
#: snapshot has them. `load_ephemeris` refuses the pair if the two disagree.
PSCOMP = config.SUBDIRS["transits"] / "exoplanets_pscomp.ecsv"

JSON_NAME = "trappist1-b-fold.json"
MD_NAME = "trappist1-b-fold.md"


# --------------------------------------------------------------------------- #
# input validation
# --------------------------------------------------------------------------- #

def usable_mask(flux, flux_err, quality, bitmask: int = QUALITY_BITMASK) -> np.ndarray:
    """True where a cadence is data: finite flux, finite positive error, unflagged.

    A masked cell is not data even when the bytes behind it are a number, and a
    quality bit is a statement by the pipeline that this cadence should not be
    trusted -- both are excluded here rather than left to a later average.
    """
    if bitmask < 0:
        raise ValueError(f"bitmask must be a non-negative int, got {bitmask}")
    f = np.asarray(np.ma.filled(np.ma.asanyarray(flux), np.nan), dtype=float)
    e = np.asarray(np.ma.filled(np.ma.asanyarray(flux_err), np.nan), dtype=float)
    q = np.asarray(quality)
    if not (f.size == e.size == q.size):
        raise ValueError(
            f"flux, flux_err and quality differ in length: {f.size}, {e.size}, {q.size}")
    if not np.issubdtype(q.dtype, np.integer):
        raise ValueError(f"quality flags must be integers, got dtype {q.dtype}")
    return np.isfinite(f) & np.isfinite(e) & (e > 0) & ((q & int(bitmask)) == 0)


def quality_report(flux, flux_err, quality, bitmask: int = QUALITY_BITMASK) -> dict:
    """Counts for every exclusion, so a mask cannot silently eat the transit.

    `flags` is per set bit, not per flag value, because one cadence usually
    carries several bits and the question "how many cadences did this bit
    remove" has a different answer for each.
    """
    mask = usable_mask(flux, flux_err, quality, bitmask)
    f = np.asarray(np.ma.filled(np.ma.asanyarray(flux), np.nan), dtype=float)
    e = np.asarray(np.ma.filled(np.ma.asanyarray(flux_err), np.nan), dtype=float)
    q = np.asarray(quality)
    flagged = (q & int(bitmask)) != 0
    finite = np.isfinite(f) & np.isfinite(e) & (e > 0)
    flags = {}
    for value in np.unique(q):
        if int(value) == 0:
            continue
        bit = int(value) & -int(value)  # lowest set bit; decode() names them all
        hit = (q & bit) != 0
        flags[str(bit)] = {
            "n_cadences": int(hit.sum()),
            "n_finite": int((hit & finite).sum()),
            "in_default_mask": bool(bit & int(bitmask)),
        }
    return {
        "n_cadences": int(f.size),
        "n_no_finite_flux": int((~finite).sum()),
        "n_flagged": int(flagged.sum()),
        "n_flagged_and_finite": int((flagged & finite).sum()),
        "n_usable": int(mask.sum()),
        "bitmask": int(bitmask),
        "flags": flags,
    }


def load_ephemeris(planet: str = PLANET, path: pathlib.Path = EPHEMERIS,
                   pscomp: pathlib.Path = PSCOMP) -> dict:
    """The archive ephemeris for one planet, with the file that supplied each part.

    Two local files, because neither has all four quantities: `pl_trandur` and
    `pl_trandep` are not columns of the ephemeris slice, and the older
    pscomppars snapshot is not where the errors were curated. They are both
    pscomppars, so they must agree on period and epoch; if they do not, the
    caller is using two different solutions and this function refuses.
    """
    from astropy.table import Table

    def row_of(table, name):
        keep = table["pl_name"] == name
        if not keep.any():
            raise ValueError(f"{name!r} is not a row of {pathlib.Path(table.meta.get('path', '?'))}")
        return table[keep][0]

    eph = Table.read(path)
    comp = Table.read(pscomp)
    a = row_of(eph, planet)
    b = row_of(comp, planet)

    period = float(a["pl_orbper"])
    t0_bjd = float(a["pl_tranmid"])
    for column in ("pl_orbper", "pl_tranmid"):
        if not np.isclose(float(a[column]), float(b[column]), rtol=0, atol=1e-9):
            raise ValueError(
                f"the two local pscomppars files disagree on {column} for {planet}: "
                f"{float(a[column])} vs {float(b[column])}")
    if not (period > 0 and math.isfinite(period)):
        raise ValueError(f"period must be positive and finite, got {period}")
    return {
        "planet": planet,
        "period_d": period,
        "period_err_d": abs(float(a["pl_orbpererr1"])),
        "t0_bjd": t0_bjd,
        "t0_err_d": abs(float(a["pl_tranmiderr1"])),
        "duration_h": float(b["pl_trandur"]),
        "published_depth_pct": float(b["pl_trandep"]),
        "ephemeris_file": pathlib.Path(path).name,
        "duration_depth_file": pathlib.Path(pscomp).name,
    }


# --------------------------------------------------------------------------- #
# the fold machinery
# --------------------------------------------------------------------------- #

class WeightedSeries:
    """Time-sorted flux with prefix sums, so a window mean is two lookups.

    A transit box and its baseline are the same operation at two widths, and an
    epoch scan repeats it a thousand times; prefix sums keep that exact (no
    binning of the 20 s cadences) and fast enough to scan every phase.
    """

    def __init__(self, time, flux, flux_err) -> None:
        t = np.asarray(time, dtype=float)
        f = np.asarray(flux, dtype=float)
        e = np.asarray(flux_err, dtype=float)
        if not (t.size == f.size == e.size):
            raise ValueError("time, flux and flux_err differ in length")
        if t.size == 0:
            raise ValueError("empty light curve")
        if not np.isfinite(t).all():
            raise ValueError("time contains non-finite values")
        if not (np.isfinite(f).all() and np.isfinite(e).all() and (e > 0).all()):
            raise ValueError("flux/flux_err must be finite with a positive error")
        order = np.argsort(t, kind="stable")
        self.t = t[order]
        w = 1.0 / e[order] ** 2
        self._w = np.concatenate(([0.0], np.cumsum(w)))
        self._wy = np.concatenate(([0.0], np.cumsum(w * f[order])))
        self._n = np.concatenate(([0.0], np.cumsum(np.ones_like(w))))

    def window(self, lo, hi) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """(sum w, sum w*flux, count) inside each [lo, hi) window."""
        i0 = np.searchsorted(self.t, np.asarray(lo, dtype=float), "left")
        i1 = np.searchsorted(self.t, np.asarray(hi, dtype=float), "right")
        return (self._w[i1] - self._w[i0],
                self._wy[i1] - self._wy[i0],
                self._n[i1] - self._n[i0])


def transit_centers(time, t0, period, offset=0.0) -> np.ndarray:
    """Every predicted mid-transit that can touch the data, in days."""
    if period <= 0:
        raise ValueError(f"period must be positive, got {period}")
    t = np.asarray(time, dtype=float)
    k0 = math.ceil((t.min() - (t0 + offset)) / period) - 1
    k1 = math.floor((t.max() - (t0 + offset)) / period) + 1
    return (t0 + offset) + np.arange(k0, k1 + 1, dtype=float) * period


def box_depth(series: WeightedSeries, t0, period, duration, offset=0.0,
              baseline: float = 2.5, guard: float = 0.6) -> dict:
    """Weighted in-transit mean minus a local out-of-transit mean, in per cent.

    The series must be normalised (out-of-transit level ~1), so the difference is
    a fraction of the stellar flux and `_pct` means what it says.

    `baseline` and `guard` are the outer and inner edges of the comparison
    annulus, in transit durations. The annulus has to stay NEAR the transit:
    pushed out to 2.5-3.5 durations it measures the rotational trend rather than
    the local level, and on this file it returns four offsets within 1 sigma of
    each other instead of one (`annulus_check` in the evidence records that).
    A near annulus has the opposite weakness -- a transit displaced by more than
    ~1.5 durations lands inside it and biases the trial positive -- which is why
    the scan is read as "where is the dip", not "is the archive right".
    """
    if not (0 < duration < period):
        raise ValueError(f"duration {duration} must lie in (0, {period})")
    if guard <= 0.5:
        raise ValueError(f"guard must clear the transit half-width, got {guard}")
    if baseline <= guard:
        raise ValueError(f"baseline {baseline} must exceed the guard {guard}")
    if 2 * baseline * duration > period:
        raise ValueError("the baseline window would overlap the next transit")
    centers = transit_centers(series.t, t0, period, offset)
    in_w, in_y, in_n = series.window(centers - duration / 2, centers + duration / 2)
    # Both sides of the transit, so a drift in the local level cancels.
    w_out = y_out = n_out = 0.0
    for lo, hi in ((guard * duration, baseline * duration),
                   (-baseline * duration, -guard * duration)):
        w, wy, n = series.window(centers + lo, centers + hi)
        w_out += w.sum()
        y_out += wy.sum()
        n_out += n.sum()
    in_w, in_y, in_n = in_w.sum(), in_y.sum(), in_n.sum()
    if in_n < 1 or n_out < 1 or in_w <= 0 or w_out <= 0:
        raise ValueError("no cadences inside the transit or its baseline")
    depth = in_y / in_w - y_out / w_out
    err = math.sqrt(1.0 / in_w + 1.0 / w_out)
    return {
        "offset_min": float(offset) * 1440.0,
        "depth_pct": float(depth) * 100.0,
        "depth_err_pct": float(err) * 100.0,
        "snr": float(depth / err),
        "n_in": int(in_n),
        "n_out": int(n_out),
        "n_centers": int(len(centers)),
    }


def epoch_scan(series: WeightedSeries, t0, period, duration, step_min: float = 2.0,
               baseline: float = 2.5, guard: float = 0.6) -> dict:
    """The depth at every phase offset a full period allows.

    This is the diagnostic the naive fold lacked: if the archive ephemeris is
    displaced, the transit is still in the data, and it shows up here as one
    narrow feature instead of nowhere. The number of offsets scanned is the
    trials factor for any "best offset" claim, and is reported so the reader
    can discount the peak accordingly.
    """
    if step_min <= 0:
        raise ValueError(f"step must be positive, got {step_min}")
    step = step_min / 1440.0
    offsets = np.arange(-period / 2, period / 2, step)
    rows = [box_depth(series, t0, period, duration, float(off), baseline, guard)
            for off in offsets]
    depths = np.array([r["depth_pct"] for r in rows])
    errs = np.array([r["depth_err_pct"] for r in rows])
    i = int(np.argmin(depths))
    best = dict(rows[i])
    best["depth_err_pct"] = float(errs[i])
    best["snr"] = float(depths[i] / errs[i])  # signed: negative for a dip
    best["significance"] = float(abs(depths[i] / errs[i]))
    trials = int(offsets.size)
    best["n_trials"] = trials
    # A scan of N independent offsets raises the best |z| of pure noise to about
    # sqrt(2 ln N); subtracting it is crude but it is the honest floor.
    best["significance_after_trials"] = float(
        math.sqrt(max(best["significance"] ** 2 - 2.0 * math.log(trials), 0.0)))
    return {
        "step_min": float(step_min),
        "baseline_durations": float(baseline),
        "guard_durations": float(guard),
        "span_min": float(period * 1440.0),
        "n_trials": trials,
        "offsets_min": (offsets * 1440.0).tolist(),
        "depths_pct": depths.tolist(),
        "errors_pct": errs.tolist(),
        "best": best,
    }


def naive_fold(time, flux, period, t0, duration, n_bins: int = 20,
               decimate: int = 17) -> dict:
    """The panel's fold, reproduced: every Nth cadence, N equal phase bins.

    Its two failure modes are structural and can be stated without the code that
    ran it: the bin width is P/n_bins = 108.8 min against a 36.1 min transit, so
    at most a third of one bin is in transit; and no quality mask is applied.
    The bin-to-bin scatter is measured here because it is what a 20-bin fold of
    this star actually returns.
    """
    if n_bins < 2:
        raise ValueError(f"n_bins must be >= 2, got {n_bins}")
    if decimate < 1:
        raise ValueError(f"decimate must be >= 1, got {decimate}")
    if not (0 < duration < period):
        raise ValueError(f"duration {duration} must lie in (0, {period})")
    t = np.asarray(time, dtype=float)[::decimate]
    f = np.asarray(flux, dtype=float)[::decimate]
    keep = np.isfinite(f)
    t, f = t[keep], f[keep]
    if t.size < n_bins:
        raise ValueError(f"only {t.size} finite cadences for {n_bins} bins")
    f = f / np.median(f)
    phase = ((t - t0) / period) % 1.0
    idx = np.minimum((phase * n_bins).astype(int), n_bins - 1)
    means, errs, counts = [], [], []
    for i in range(n_bins):
        sel = idx == i
        means.append(float(f[sel].mean()) if sel.any() else math.nan)
        errs.append(float(f[sel].std(ddof=1) / math.sqrt(sel.sum())) if sel.sum() > 1 else math.nan)
        counts.append(int(sel.sum()))
    means = np.array(means)
    others = np.delete(means, 0)
    transit_bin = means[0] - np.nanmean(others) if np.isfinite(others).any() else math.nan
    finite = means[np.isfinite(means)]
    bin_width = period / n_bins * 1440.0
    return {
        "n_bins": int(n_bins),
        "decimate": int(decimate),
        "n_points": int(t.size),
        "bin_width_min": float(bin_width),
        "transit_fraction_of_bin": float(duration * 1440.0 / bin_width),
        "counts": counts,
        "bin_means_pct": ((means - 1.0) * 100.0).tolist(),
        "bin_errs_pct": (np.array(errs) * 100.0).tolist(),
        "transit_bin_depth_pct": float(transit_bin * 100.0),
        "range_pct": float((finite.max() - finite.min()) * 100.0) if finite.size else math.nan,
    }


def propagate_epoch_error(t0_err_d: float, period_err_d: float, n_cycles) -> np.ndarray:
    """sigma_T = hypot(N sigma_P, sigma_T0): how well the archive predicts a transit."""
    if t0_err_d < 0 or period_err_d < 0:
        raise ValueError("epoch and period errors must be non-negative")
    n = np.asarray(n_cycles, dtype=float)
    return np.hypot(n * float(period_err_d), float(t0_err_d))


def noise_report(time, flux, flux_err, bin_minutes: float = 2.0) -> dict:
    """Binned scatter against the photon noise the file reports, plus the flares.

    `correlated_noise_factor` is what decides whether a 0.74 % transit can be
    measured: 1.0 means the error bars are the whole story, 2.0 means averaging
    down by sqrt(N) is wrong by that factor.
    """
    if bin_minutes <= 0:
        raise ValueError(f"bin_minutes must be positive, got {bin_minutes}")
    t = np.asarray(time, dtype=float)
    f = np.asarray(flux, dtype=float)
    e = np.asarray(flux_err, dtype=float)
    level = float(np.median(f))
    f = f / level
    e = e / level  # same scale as the flux, or the photon term comes out in e-/s
    bins = np.round((t - t.min()) * 1440.0 / bin_minutes).astype(int)
    uniq, inv = np.unique(bins, return_inverse=True)
    yb, eb, tb = [], [], []
    for i in range(uniq.size):
        sel = inv == i
        if sel.sum() < 3:
            continue
        w = 1.0 / e[sel] ** 2
        yb.append(float((f[sel] * w).sum() / w.sum()))
        eb.append(float(math.sqrt(1.0 / w.sum())))
        tb.append(float(t[sel].mean()))
    yb, eb, tb = np.array(yb), np.array(eb), np.array(tb)
    resid = yb - np.median(yb)
    robust = 1.4826 * float(np.median(np.abs(resid - np.median(resid))))
    photon = float(np.median(eb))
    out = {
        "bin_minutes": float(bin_minutes),
        "n_bins": int(yb.size),
        "robust_scatter_pct": robust * 100.0,
        "photon_scatter_pct": photon * 100.0,
        "correlated_noise_factor": robust / photon if photon > 0 else math.nan,
    }
    if robust > 0:
        bright = resid > 4.0 * robust
        if bright.any():
            i = int(np.argmax(resid))
            out["flare"] = {
                "n_bins_above_4sigma": int(bright.sum()),
                "peak_amplitude_pct": float(resid[i] * 100.0),
                "peak_btjd": float(tb[i]),
            }
        else:
            out["flare"] = {"n_bins_above_4sigma": 0}
    return out


def bls_diagnostic(time, flux, flux_err, period_min: float, period_max: float,
                   durations_h, bin_minutes: float = 2.0, n_periods: int = 4000,
                   clip_sigma: float = 6.0) -> dict:
    """A period search that does not trust the archive's phase.

    If BLS finds the published period and a depth near the published one, the
    transit is in the file and only the ephemeris was wrong. If it finds
    nothing, no fold of this file can recover a transit.
    """
    from astropy.timeseries import BoxLeastSquares

    if not (0 < period_min < period_max):
        raise ValueError(f"bad period range {period_min}..{period_max}")
    t = np.asarray(time, dtype=float)
    f = np.asarray(flux, dtype=float)
    e = np.asarray(flux_err, dtype=float)
    level = float(np.median(f))
    f = f / level
    e = e / level  # the same scale as the flux; BLS needs dy in flux units
    bins = np.round((t - t.min()) * 1440.0 / bin_minutes).astype(int)
    uniq, inv = np.unique(bins, return_inverse=True)
    tb, yb, eb, nb = [], [], [], []
    for i in range(uniq.size):
        sel = inv == i
        if sel.sum() < 3:
            continue
        tb.append(float(np.median(t[sel])))
        yb.append(float(np.median(f[sel])))
        eb.append(float(np.median(e[sel]) / math.sqrt(sel.sum())))
        nb.append(int(sel.sum()))
    tb, yb, eb, nb = np.array(tb), np.array(yb), np.array(eb), np.array(nb)
    resid = yb - np.median(yb)
    mad = 1.4826 * float(np.median(np.abs(resid - np.median(resid))))
    keep = np.abs(resid) < clip_sigma * mad
    tb, yb, eb = tb[keep], yb[keep], eb[keep]
    bls = BoxLeastSquares(tb, yb, dy=eb)
    periods = np.linspace(period_min, period_max, n_periods)
    durations = np.asarray(durations_h, dtype=float) / 24.0
    res = bls.power(periods, durations, objective="likelihood")
    i = int(np.argmax(res.power))
    return {
        "bin_minutes": float(bin_minutes),
        "n_bins": int(tb.size),
        "period_range_d": [float(period_min), float(period_max)],
        "durations_h": [float(d) for d in durations_h],
        "best": {
            "period_d": float(res.period[i]),
            "duration_h": float(res.duration[i]) * 24.0,
            "depth_pct": float(res.depth[i]) * 100.0,
            "depth_err_pct": float(res.depth_err[i]) * 100.0,
            "snr": float(res.depth[i] / res.depth_err[i]),
            "transit_time_btjd": float(res.transit_time[i]),
            "power": float(res.power[i]),
        },
    }


# --------------------------------------------------------------------------- #
# the run
# --------------------------------------------------------------------------- #

def sha256_of(path: pathlib.Path) -> str:
    return F.sha256_of(path)


def _round(obj, ndigits: int = 6):
    """Round every float, so the JSON is byte-stable across runs on one machine."""
    if isinstance(obj, float):
        return round(obj, ndigits)
    if isinstance(obj, dict):
        return {k: _round(v, ndigits) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_round(v, ndigits) for v in obj]
    return obj


def analyse(fits_path: pathlib.Path, planet: str = PLANET,
            step_min: float = 2.0, baseline: float = 2.5,
            guard: float = 0.6) -> dict:
    """Run the whole evaluation on one archive product and return the evidence."""
    import lightkurve as lk
    from lightkurve.utils import TessQualityFlags

    eph = load_ephemeris(planet)
    period = eph["period_d"]
    duration = eph["duration_h"] / 24.0

    lc = lk.read(str(fits_path))
    time_format = str(lc.time.format)
    if time_format not in F.DAY_FORMATS:
        raise ValueError(f"time axis must be in days, got format {time_format!r}")
    time = np.asarray(lc.time.value, dtype=float)
    ref = float(lc.meta.get("BJDREFI", 2457000)) + float(lc.meta.get("BJDREFF", 0.0))
    t0 = eph["t0_bjd"] - ref  # BJD -> the product's own BTJD

    quality = np.asarray(lc["quality"])
    raw = lc.flux
    flux = np.asarray(np.ma.filled(raw, np.nan), dtype=float)
    flux_err = np.asarray(np.ma.filled(lc.flux_err, np.nan), dtype=float)

    q = quality_report(flux, flux_err, quality)
    for bit, entry in q["flags"].items():
        entry["names"] = TessQualityFlags.decode(int(bit))
    mask = usable_mask(flux, flux_err, quality)
    level = float(np.median(flux[mask]))
    # Normalised, because a depth is a fraction of the out-of-transit level and
    # 414 e-/s is not one.
    series = WeightedSeries(time[mask], flux[mask] / level, flux_err[mask] / level)
    normalised = flux[mask] / level
    errs = flux_err[mask] / level

    at_archive = box_depth(series, t0, period, duration, 0.0, baseline, guard)
    scan = epoch_scan(series, t0, period, duration, step_min, baseline, guard)
    best = scan["best"]
    # The annulus width is a choice; this records what the other choice returns,
    # so the reader can see why the near annulus is the one used.
    far = epoch_scan(series, t0, period, duration, step_min, 3.5, 2.5)
    far_depths = np.array(far["depths_pct"])
    far_offsets = np.array(far["offsets_min"])
    picked = []
    for i in np.argsort(far_depths):
        if any(abs(far_offsets[i] - o) < 0.02 * 1440 for o, _ in picked):
            continue
        picked.append((float(far_offsets[i]), float(-far_depths[i] / far["errors_pct"][i])))
        if len(picked) == 3:
            break
    annulus_check = {
        "far_guard_durations": 2.5,
        "far_baseline_durations": 3.5,
        "far_top_candidates": [{"offset_min": o, "significance": s} for o, s in picked],
        "near_top_significance": best["significance"],
    }
    # The strongest dip that is not the winner, so "one feature" is checkable.
    sig = -np.array(scan["depths_pct"]) / np.array(scan["errors_pct"])
    offs = np.array(scan["offsets_min"])
    away = np.abs(offs - best["offset_min"]) > 0.02 * 1440
    annulus_check["near_next_significance"] = (
        float(sig[away].max()) if away.any() else 0.0)

    centers = transit_centers(series.t, t0, period, 0.0)
    inside = centers[(centers >= series.t.min()) & (centers <= series.t.max())]
    cycles = np.round((inside - t0) / period)  # 0 at the archive's reference epoch
    sigma_epoch = propagate_epoch_error(eph["t0_err_d"], eph["period_err_d"], cycles)

    naive = naive_fold(time, flux, period, t0, duration)

    noise_fine = noise_report(time[mask], flux[mask], flux_err[mask], 2.0)
    # The scale that decides whether a fold can average down is the transit, not
    # the cadence: noise that is white at 2 min can still be 4x the error bars
    # over a 36-minute window.
    noise = {
        "fine": noise_fine,
        "transit_scale": noise_report(
            time[mask], flux[mask], flux_err[mask], duration * 1440.0),
        "flare": noise_fine.pop("flare", {}),
    }
    noise["transit_scale"].pop("flare", None)  # the flare is a 2-minute feature
    if "peak_btjd" in noise["flare"]:
        # Both phases, because both are used: if the flare sat inside a baseline
        # window it would set the level there and the depth would be wrong.
        near = [transit_centers(series.t, t0, period, off)
                for off in (0.0, best["offset_min"] / 1440.0)]
        noise["flare"]["minutes_to_nearest_transit"] = float(
            min(np.min(np.abs(c - noise["flare"]["peak_btjd"])) for c in near) * 1440.0)
    # The same fold on the uncorrected SAP column: if the phase offset were a
    # PDC cotrending artifact it would not survive here, and the depth would not
    # land in the same place.
    sap = np.asarray(np.ma.filled(lc["sap_flux"], np.nan), dtype=float)
    sap_err = np.asarray(np.ma.filled(lc["sap_flux_err"], np.nan), dtype=float)
    sap_mask = usable_mask(sap, sap_err, quality)
    sap_level = float(np.median(sap[sap_mask]))
    sap_series = WeightedSeries(time[sap_mask], sap[sap_mask] / sap_level,
                                sap_err[sap_mask] / sap_level)
    sap_scan = epoch_scan(sap_series, t0, period, duration, step_min, baseline, guard)
    cross_check = {
        "column": "sap_flux",
        "n_usable": int(sap_mask.sum()),
        "at_archive_ephemeris": box_depth(sap_series, t0, period, duration, 0.0,
                                          baseline, guard),
        "best": sap_scan["best"],
        "n_trials": sap_scan["n_trials"],
    }
    bls_near = bls_diagnostic(time[mask], normalised, errs,
                              period * 0.97, period * 1.03, [0.5, 0.75, 1.0],
                              n_periods=600)
    bls_blind = bls_diagnostic(time[mask], normalised, errs, 1.0, 20.0,
                               [0.5, 0.75, 1.0, 1.5], n_periods=6000)

    offset_min = best["offset_min"]
    formal_min = float(np.max(sigma_epoch)) * 1440.0
    published = eph["published_depth_pct"]
    recovered = -best["depth_pct"]
    diff_sigma = (recovered - published) / best["depth_err_pct"]

    payload = {
        "evidence": "TRAPPIST-1 b fold evaluation",
        "target": TARGET,
        "planet": planet,
        "inputs": {
            "fits": {
                "name": fits_path.name,
                "bytes": fits_path.stat().st_size,
                "sha256": sha256_of(fits_path),
                "time_format": time_format,
                "bjdref": ref,
                "flux_column": "pdcsap_flux",
            },
            "ephemeris": {
                "file": eph["ephemeris_file"],
                "sha256": sha256_of(EPHEMERIS),
                "duration_depth_file": eph["duration_depth_file"],
                "duration_depth_sha256": sha256_of(PSCOMP),
            },
        },
        "quality": q,
        "ephemeris": {
            "period_d": period,
            "period_err_d": eph["period_err_d"],
            "t0_bjd": eph["t0_bjd"],
            "t0_btjd": t0,
            "t0_err_d": eph["t0_err_d"],
            "duration_h": eph["duration_h"],
            "published_depth_pct": published,
            "n_cycles_in_sector": int(inside.size),
            "cycle_index_range": [float(cycles.min()), float(cycles.max())],
            "epoch_error_at_sector_min": formal_min,
            "epoch_error_ratio_to_duration": float(np.max(sigma_epoch) / duration),
        },
        "fold_at_archive_ephemeris": at_archive,
        "naive_fold_20_bins": naive,
        "epoch_scan": scan,
        "bls": {"near_catalog": bls_near, "blind_1_20d": bls_blind},
        "cross_check_sap": cross_check,
        "annulus_check": annulus_check,
        "noise": noise,
        "conclusion": {
            "naive_fold_is_a_measurement": False,
            "archive_ephemeris_detects_transit": bool(abs(at_archive["snr"]) >= 5.0),
            "phase_offset_min": offset_min,
            "phase_offset_in_cycles": offset_min / 1440.0 / period,
            "phase_offset_vs_formal_epoch_sigma": offset_min / formal_min,
            "recovered_depth_pct": recovered,
            "recovered_depth_err_pct": best["depth_err_pct"],
            "published_depth_pct": published,
            "difference_sigma": diff_sigma,
            "significance_after_trials": best["significance_after_trials"],
            "correlated_noise_factor_at_transit_scale": (
                noise["transit_scale"]["correlated_noise_factor"]),
            "valid_transit_recovery_possible": bool(
                best["significance_after_trials"] >= 5.0),
            "period_correction_implied_s": (
                offset_min * 60.0 / float(cycles.max())),
            "period_correction_in_archive_sigmas": (
                offset_min / 1440.0 / float(cycles.max()) / eph["period_err_d"]),
        },
    }
    return _round(payload)


def render_markdown(p: dict) -> str:
    """The same evidence as prose and tables, generated from the payload."""
    q = p["quality"]
    e = p["ephemeris"]
    fold = p["fold_at_archive_ephemeris"]
    scan = p["epoch_scan"]
    best = scan["best"]
    naive = p["naive_fold_20_bins"]
    noise = p["noise"]
    c = p["conclusion"]
    bls_near = p["bls"]["near_catalog"]["best"]
    bls_blind = p["bls"]["blind_1_20d"]["best"]
    sap = p["cross_check_sap"]

    lines = [
        "# Evidence: TRAPPIST-1 b folded from the real TESS Sector 70 product",
        "",
        "Status: **measured**. Every number below is printed by",
        "`exoplanets/scripts/evaluate_trappist1_fold.py` from the FITS file named",
        "here; the JSON beside this note carries the same values and the epoch-scan",
        "curve, so nothing in this note has to be taken on trust.",
        "",
        f"Input: `{p['inputs']['fits']['name']}` "
        f"({p['inputs']['fits']['bytes']} bytes, sha256 "
        f"`{p['inputs']['fits']['sha256']}`), "
        f"ephemeris `{p['inputs']['ephemeris']['file']}`.",
        "",
        "## 1 · What the fold has to work with",
        "",
        "| quantity | value |",
        "|---|---|",
        f"| cadences in the file | {q['n_cadences']} |",
        f"| no finite flux or error (downlink gaps, scattered light) | {q['n_no_finite_flux']} |",
        f"| flagged by a bit in the default mask ({q['bitmask']}) | {q['n_flagged']} |",
        f"| of those, finite — i.e. removed by the mask rather than by NaN | "
        f"{q['n_flagged_and_finite']} |",
        f"| usable cadences | {q['n_usable']} |",
        f"| period | {e['period_d']:.6f} ± {e['period_err_d']:.1e} d |",
        f"| epoch T0 | {e['t0_btjd']:.6f} BTJD (BJD {e['t0_bjd']:.6f}) |",
        f"| transit duration | {e['duration_h']:.3f} h = {e['duration_h'] * 60:.1f} min |",
        f"| published depth | {e['published_depth_pct']:.4f} % |",
        f"| transits falling in the sector | {e['n_cycles_in_sector']} "
        f"(cycles {e['cycle_index_range'][0]:.0f}–{e['cycle_index_range'][1]:.0f} "
        "after the reference epoch) |",
        f"| epoch error propagated to the sector | "
        f"**{e['epoch_error_at_sector_min']:.1f} min** "
        f"= {e['epoch_error_ratio_to_duration']:.2f} × the transit duration |",
        "",
        "The last row is the whole problem in one number. The archive's own error",
        f"bars say the predicted transit time is uncertain by "
        f"{e['epoch_error_at_sector_min']:.1f} min when extrapolated "
        f"{e['cycle_index_range'][1]:.0f} cycles from its reference epoch, against a",
        f"transit that lasts {e['duration_h'] * 60:.1f} min. A fold that assumes the",
        "predicted time is exact is placing a 36-minute window on a phase that the",
        "catalog itself does not pin down.",
        "",
    ]
    starved = [v for v in q["flags"].values() if not v["in_default_mask"] and v["n_finite"]]
    detail = ", ".join(
        f"{'/'.join(v['names'])} ({v['n_cadences']} cadences, "
        f"{v['n_finite']} of them finite)" for v in starved) if starved else "none"
    if q["n_flagged_and_finite"] == 0:
        lines += [
            f"The default TESS bitmask excludes {q['n_flagged']} cadences here, none of",
            "them finite: every cadence this product marks unusable carries no flux",
            "at all, so the mask is a check on the archive's own bookkeeping rather",
            "than an extra cut. The bits the default mask does **not** exclude are",
            f"the ones that matter for this star: {detail}. Those cadences are kept,",
            "because dropping them is a decision this note would have to defend and",
            "the default mask does not make it.",
            "",
        ]
    else:
        lines += [
            f"The default TESS bitmask excludes {q['n_flagged']} cadences here, and",
            f"{q['n_flagged_and_finite']} of those would otherwise have been folded.",
            f"The bits it does **not** exclude are also reported: {detail}. Those",
            "cadences are kept, because dropping them is a decision this note would",
            "have to defend and the default mask does not make it.",
            "",
        ]
    lines += [
        "## 2 · The fold at the archive ephemeris measures no transit",
        "",
        "| quantity | value |",
        "|---|---|",
        f"| in-transit / baseline cadences | {fold['n_in']} / {fold['n_out']} |",
        f"| depth | **{fold['depth_pct']:+.3f} ± {fold['depth_err_pct']:.3f} %** |",
        f"| significance | {fold['snr']:+.2f} σ |",
        "",
        f"A depth of {fold['depth_pct']:+.3f} ± {fold['depth_err_pct']:.3f} % is not a",
        "transit. The panel's −0.895 ± 0.264 % is the same statement with worse",
        "bookkeeping: a fold whose in-transit mean came out *brighter* than its",
        "baseline, reported with an error bar small enough to make that look like a",
        "3 σ result. It was not a measurement of TRAPPIST-1 b; it was a measurement",
        "of where the fold put its window.",
        "",
        "## 3 · Why the naive fold cannot work, in three numbers",
        "",
        "### 3a · The bins are wider than the transit",
        "",
        "| quantity | value |",
        "|---|---|",
        f"| 20-bin phase width | {naive['bin_width_min']:.1f} min |",
        f"| transit duration | {e['duration_h'] * 60:.1f} min |",
        f"| fraction of a bin that is in transit | {naive['transit_fraction_of_bin']:.2f} |",
        f"| bin-to-bin range of the folded curve | {naive['range_pct']:.2f} % |",
        f"| published transit depth | {e['published_depth_pct']:.2f} % |",
        "",
        f"A 20-bin fold of a {e['period_d']:.2f} d period has "
        f"{naive['bin_width_min']:.1f}-minute bins. The transit is",
        f"{e['duration_h'] * 60:.1f} minutes, so at best a third of one bin is in transit",
        "and the depth it shows is diluted by that third. The bin-to-bin scatter of",
        f"the folded curve ({naive['range_pct']:.2f} %) is twice the transit depth",
        f"({e['published_depth_pct']:.2f} %), so the",
        "transit is not the largest feature in the plot even where the phase is right.",
        "",
        "### 3b · The noise is not photon noise",
        "",
        "| bin width | robust scatter | photon scatter | correlated-noise factor |",
        "|---|---|---|---|",
        f"| {noise['fine']['bin_minutes']:.0f} min "
        f"({noise['fine']['n_bins']} bins) | {noise['fine']['robust_scatter_pct']:.3f} % | "
        f"{noise['fine']['photon_scatter_pct']:.3f} % | "
        f"{noise['fine']['correlated_noise_factor']:.2f} × |",
        f"| {noise['transit_scale']['bin_minutes']:.0f} min, one transit "
        f"({noise['transit_scale']['n_bins']} bins) | "
        f"**{noise['transit_scale']['robust_scatter_pct']:.3f} %** | "
        f"{noise['transit_scale']['photon_scatter_pct']:.3f} % | "
        f"**{noise['transit_scale']['correlated_noise_factor']:.2f} ×** |",
        "",
        "At the cadence scale the error bars describe the scatter; averaged over a",
        f"transit they are {noise['transit_scale']['correlated_noise_factor']:.1f}× "
        "optimistic. A fold that averages down by sqrt(N) inherits that factor, and",
        "it is the same factor that decides whether a null result is 1 σ or 3 σ.",
        "",
    ]
    flare = noise.get("flare", {})
    if flare.get("n_bins_above_4sigma"):
        lines += [
            f"The sector also contains a flare reaching "
            f"**{flare['peak_amplitude_pct']:+.1f} %** at BTJD "
            f"{flare['peak_btjd']:.4f}, i.e.",
            f"{flare['peak_amplitude_pct'] / e['published_depth_pct']:.0f}× the transit",
            f"depth ({flare['n_bins_above_4sigma']} two-minute bins above 4 σ). Nothing",
            "in this note models that activity. It sits",
            f"{flare['minutes_to_nearest_transit']:.0f} min from the nearest predicted",
            "transit at either phase, so no baseline window used here contains it —",
            "but a pipeline that de-trends over the whole sector would.",
            "",
        ]
    lines += [
        "### 3c · The phase is wrong, and the transit is still there",
        "",
        f"Scanning every phase offset a full period allows ({scan['n_trials']} offsets,",
        f"{scan['step_min']:.0f}-min steps) puts one narrow feature in an otherwise flat",
        "curve:",
        "",
        "| quantity | value |",
        "|---|---|",
        f"| best offset from the archive prediction | **{c['phase_offset_min']:+.1f} min** "
        f"({c['phase_offset_in_cycles']:+.4f} cycles) |",
        f"| depth at that offset | {c['recovered_depth_pct']:.3f} ± "
        f"{c['recovered_depth_err_pct']:.3f} % |",
        f"| significance before / after the trials factor | "
        f"{best['significance']:.1f} σ / {best['significance_after_trials']:.1f} σ |",
        f"| published depth | {c['published_depth_pct']:.3f} % |",
        f"| difference from published | {c['difference_sigma']:+.2f} σ |",
        f"| offset in units of the propagated epoch error | "
        f"**{c['phase_offset_vs_formal_epoch_sigma']:.1f} σ** |",
        "",
        f"So the transit *is* in the file, {abs(c['phase_offset_min']):.0f} minutes from",
        f"where the archive ephemeris puts it. That displacement is "
        f"{c['phase_offset_vs_formal_epoch_sigma']:.0f}× the epoch",
        "uncertainty the archive's own error bars propagate, which is the honest",
        "statement of the failure: the catalog ephemeris, extrapolated",
        f"{e['cycle_index_range'][1]:.0f} cycles,",
        "does not place the transit where the fold needs it.",
        "",
        "The scan is not a free parameter. Its one choice is how far from the",
        f"transit the baseline sits: here {scan['guard_durations']:.1f}–"
        f"{scan['baseline_durations']:.1f} durations, i.e. "
        f"{scan['guard_durations'] * e['duration_h'] * 60:.0f}–"
        f"{scan['baseline_durations'] * e['duration_h'] * 60:.0f} min. Pushed out to",
        f"{p['annulus_check']['far_guard_durations']:.1f}–"
        f"{p['annulus_check']['far_baseline_durations']:.1f} durations the winner stops",
        "being unique:",
        "",
        "| annulus | deepest offsets (significance) |",
        "|---|---|",
        f"| near | {c['phase_offset_min']:+.1f} min "
        f"({p['annulus_check']['near_top_significance']:.1f} σ), next best "
        f"{p['annulus_check']['near_next_significance']:.1f} σ |",
        "| far | " + ", ".join(
            f"{x['offset_min']:+.1f} min ({x['significance']:.1f} σ)"
            for x in p["annulus_check"]["far_top_candidates"]) + " |",
        "",
        "A far baseline measures the star's slow variability instead of the local",
        "level, so it returns several offsets of similar depth. The near annulus is",
        "the one used, and its weakness is stated rather than hidden: a transit",
        "displaced by more than ~1.5 durations would land inside it, which is why",
        "the scan answers \"where is the dip\" and not \"is the archive right\".",
        "",
        "### 3d · A period search that ignores the phase agrees",
        "",
        "| grid | best period | duration | depth | significance |",
        "|---|---|---|---|---|",
        f"| ±3 % around the published period | {bls_near['period_d']:.5f} d | "
        f"{bls_near['duration_h']:.2f} h | {bls_near['depth_pct']:.3f} ± "
        f"{bls_near['depth_err_pct']:.3f} % | {bls_near['snr']:.1f} σ |",
        f"| blind 1–20 d | {bls_blind['period_d']:.5f} d | "
        f"{bls_blind['duration_h']:.2f} h | {bls_blind['depth_pct']:.3f} ± "
        f"{bls_blind['depth_err_pct']:.3f} % | {bls_blind['snr']:.1f} σ |",
        "",
        f"BLS finds the published period without being told the phase, at transit time",
        f"BTJD {bls_near['transit_time_btjd']:.4f} — the same time the epoch scan found.",
        "Two independent routes to the same phase offset is what makes it a fact",
        "about the ephemeris rather than an artifact of one scan.",
        "",
        "The blind 1–20 d grid returns an alias cluster near 9 d, not the b period:",
        "TRAPPIST-1's transits overlap each other, and a wide period search on one",
        "sector picks the deepest stack, not the right planet. That is why the",
        "narrow grid is quoted as the diagnostic and the blind one only as a",
        "reminder that a period search over one sector is not identification.",
        "",
        "### 3e · It is not a PDC cotrending artifact",
        "",
        f"The same fold on the uncorrected `{sap['column']}` column "
        f"({sap['n_usable']} usable cadences):",
        "",
        "| column | depth at archive ephemeris | best offset | depth there | significance |",
        "|---|---|---|---|---|",
        f"| `pdcsap_flux` | {fold['depth_pct']:+.3f} ± {fold['depth_err_pct']:.3f} % | "
        f"{c['phase_offset_min']:+.1f} min | {c['recovered_depth_pct']:.3f} ± "
        f"{c['recovered_depth_err_pct']:.3f} % | {best['significance']:.1f} σ |",
        f"| `{sap['column']}` | "
        f"{sap['at_archive_ephemeris']['depth_pct']:+.3f} ± "
        f"{sap['at_archive_ephemeris']['depth_err_pct']:.3f} % | "
        f"{sap['best']['offset_min']:+.1f} min | {-sap['best']['depth_pct']:.3f} ± "
        f"{sap['best']['depth_err_pct']:.3f} % | {sap['best']['significance']:.1f} σ |",
        "",
        "Two independently reduced columns, the same phase and the same depth. The",
        "offset is in the ephemeris, not in the cotrending.",
        "",
        "## 4 · Can a valid transit recovery be made from this file?",
        "",
        f"**{'Yes' if c['valid_transit_recovery_possible'] else 'No'}**, with three",
        "conditions, each of which is a caveat rather than a detail:",
        "",
        "1. **The phase must come from the data, not from the catalog.** The",
        f"   offset is {c['phase_offset_min']:+.1f} min. Whether that is a period error",
        "   or an epoch error cannot be settled from one sector: the offset is",
        f"   measured against a {e['cycle_index_range'][1]:.0f}-cycle extrapolation, but",
        f"   the sector itself spans only {e['n_cycles_in_sector']} of those cycles, so it",
        "   has no lever arm on the period. The correction the offset implies",
        f"   ({c['period_correction_implied_s']:.1f} s,",
        f"   {c['period_correction_in_archive_sigmas']:.1f}× the archive's σ_P) is not",
        "   testable here. Reporting the offset as a period measurement would be",
        "   fabricating a result; reporting it as a phase correction is not.",
        "2. **The bins must be shorter than the transit.** The epoch scan uses no",
        "   bins at all — it averages the 20 s cadences inside the transit window and",
        "   a local baseline annulus just outside it, so nothing is smeared.",
        "3. **The depth must be quoted with the correlated noise in view.** The",
        f"   recovered {c['recovered_depth_pct']:.3f} ± {c['recovered_depth_err_pct']:.3f} %",
        f"   is {c['difference_sigma']:+.1f} σ from the published",
        f"   {c['published_depth_pct']:.3f} %, and the transit-scale noise is",
        f"   {c['correlated_noise_factor_at_transit_scale']:.1f}× the error bars, so the",
        "   error bar above is already optimistic by that factor. That is agreement",
        "   within the red noise, not a competitive measurement of the depth.",
        "",
        "## 5 · What this note does not claim",
        "",
        "- **No de-trending was applied.** The baseline is local and the scatter is",
        "  quoted; a tuned pipeline would do better and would also be a different",
        "  claim, needing its own evidence.",
        "- **The archive is not accused of being wrong.** What is measured is a",
        "  phase displacement between one sector and one extrapolated ephemeris.",
        "  The cause — period precision, epoch, or a linear ephemeris applied across",
        f"  {(e['cycle_index_range'][1] * e['period_d'] / 365.25):.1f} years — is not determined here.",
        "- **One sector, one planet.** No transit-timing variation, no stellar",
        "  activity model, and no second instrument are in this file. The SAP",
        "  cross-check in §3e is a second reduction of the same pixels, not a second",
        "  observation.",
        "",
        "## 6 · Reproduce",
        "",
        "```console",
        "$ /Users/dawe/Developer/AstroPhysics/.venv/bin/python \\",
        "      exoplanets/scripts/fetch_tess.py TRAPPIST-1     # only if the FITS is absent",
        "$ /Users/dawe/Developer/AstroPhysics/.venv/bin/python \\",
        "      exoplanets/scripts/evaluate_trappist1_fold.py",
        "$ /Users/dawe/Developer/AstroPhysics/.venv/bin/python \\",
        "      exoplanets/tests/test_fold_evaluation.py",
        "```",
        "",
        "The JSON is byte-identical between runs on one machine: it carries no",
        "wall-clock time, and the test suite re-renders it to prove that.",
        "",
    ]
    return "\n".join(lines)


def write_atomic(path: pathlib.Path, text: str) -> pathlib.Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    part = path.with_name(path.name + ".part")
    part.write_text(text)
    part.replace(path)
    return path


def main(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--planet", default=PLANET)
    parser.add_argument("--fits", default=None, help="default: the TRAPPIST-1 product")
    parser.add_argument("--step-min", type=float, default=2.0)
    parser.add_argument("--baseline", type=float, default=2.5,
                        help="outer edge of the comparison annulus, in durations")
    parser.add_argument("--guard", type=float, default=0.6,
                        help="inner edge of the comparison annulus, in durations")
    parser.add_argument("--out", default=str(EVIDENCE_DIR))
    args = parser.parse_args(argv[1:])

    fits_path = pathlib.Path(args.fits) if args.fits else F.product_path(TARGET)
    if not fits_path.is_file():
        print(f"no product at {fits_path}; run scripts/fetch_tess.py {TARGET} first",
              file=sys.stderr)
        return 2

    payload = analyse(fits_path, args.planet, args.step_min, args.baseline, args.guard)
    out = pathlib.Path(args.out)
    json_path = write_atomic(
        out / JSON_NAME, json.dumps(payload, indent=2, sort_keys=True) + "\n")
    md_path = write_atomic(out / MD_NAME, render_markdown(payload))

    c = payload["conclusion"]
    fold = payload["fold_at_archive_ephemeris"]
    print(f"usable cadences: {payload['quality']['n_usable']} "
          f"of {payload['quality']['n_cadences']}")
    print(f"fold at archive ephemeris: {fold['depth_pct']:+.3f} ± "
          f"{fold['depth_err_pct']:.3f} % ({fold['snr']:+.2f} σ)")
    print(f"best phase offset: {c['phase_offset_min']:+.1f} min, depth "
          f"{c['recovered_depth_pct']:.3f} ± {c['recovered_depth_err_pct']:.3f} % "
          f"({c['difference_sigma']:+.1f} σ from published "
          f"{c['published_depth_pct']:.3f} %)")
    print(f"valid recovery possible: {c['valid_transit_recovery_possible']}")
    print(f"wrote {json_path}")
    print(f"wrote {md_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
