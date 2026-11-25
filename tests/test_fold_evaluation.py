"""Tests for the honest TRAPPIST-1 fold evaluation.

Run with:

    ~/Developer/AstroPhysics/.venv/bin/python exoplanets/tests/test_fold_evaluation.py

Plain script, no pytest, for the same reason as the other tests here: the
workspace venv does not ship pytest.

What is tested is the machinery that decides the conclusion, on curves with
hand-computed answers:

  * the quality mask, because a mask that eats the transit or keeps a cosmic ray
    silently moves every depth in the file;
  * the box depth and the epoch scan, because "the fold found nothing" and "the
    fold looked in the wrong place" are different claims and only a scan that
    recovers an injected transit at an injected offset can tell them apart;
  * the naive 20-bin fold, because its dilution is the explanation it is being
    used to support;
  * the ephemeris loader, because the BJD -> BTJD conversion is one subtraction
    away from being wrong by 2 457 000 days.

The real product is tested too, but only with a coarse scan: the point is that
the phase offset is still there, not to re-derive it to the last second.
"""

from __future__ import annotations

import contextlib
import json
import math
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "scripts"))

import evaluate_trappist1_fold as E  # noqa: E402


@contextlib.contextmanager
def raises(match: str, exc_type=ValueError):
    try:
        yield
    except exc_type as exc:
        assert match in str(exc), f"expected {match!r} in {exc!r}"
    else:
        raise AssertionError(f"no {exc_type.__name__} mentioning {match!r}")


PERIOD = 1.51
T0 = 100.0
DURATION = 0.6 / 24.0  # 0.6 h
DEPTH = 0.007  # 0.7 %


def synthetic(depth: float = DEPTH, offset: float = 0.0, cadence_s: float = 30.0,
              days: float = 20.0, scatter: float = 0.01, seed: int = 7,
              n_cadences: int | None = None):
    """A flat curve with one box transit per period, at a known phase offset."""
    rng = np.random.default_rng(seed)
    n = n_cadences or int(days * 86400.0 / cadence_s)
    time = T0 + np.arange(n) * cadence_s / 86400.0
    flux = 1.0 + rng.normal(0.0, scatter, n)
    centres = E.transit_centers(time, T0, PERIOD, offset)
    for c in centres:
        flux[np.abs(time - c) < DURATION / 2] -= depth
    return time, flux, np.full(n, scatter)


def series(depth=DEPTH, offset=0.0, **kwargs):
    t, f, e = synthetic(depth=depth, offset=offset, **kwargs)
    return E.WeightedSeries(t, f, e)


# --------------------------------------------------------------------------- #
# the mask
# --------------------------------------------------------------------------- #

def test_default_bitmask_matches_lightkurve():
    """The literal is a pin on the library, not a number invented here."""
    from lightkurve.utils import TessQualityFlags

    assert E.QUALITY_BITMASK == int(TessQualityFlags.DEFAULT_BITMASK), (
        E.QUALITY_BITMASK, int(TessQualityFlags.DEFAULT_BITMASK))


def test_usable_mask_excludes_flagged_cadences():
    flux = np.ones(5)
    err = np.ones(5) * 0.01
    quality = np.array([0, 1, 0, 0, 0])  # bit 1 = attitude tweak, in the default
    mask = E.usable_mask(flux, err, quality)
    assert list(mask) == [True, False, True, True, True], mask


def test_usable_mask_keeps_a_bit_that_is_not_in_the_default_mask():
    """Straylight2 (4096) is not in the default mask; silently dropping it would
    be a data decision nobody recorded."""
    flux = np.ones(3)
    err = np.ones(3) * 0.01
    quality = np.array([0, 4096, 64])  # neither bit is in the default mask
    assert list(E.usable_mask(flux, err, quality)) == [True, True, True]


def test_usable_mask_excludes_masked_and_nonfinite_cells():
    data = np.array([1.0, 1.0, 1.0, 1.0])
    flux = np.ma.MaskedArray(data, mask=[True, False, False, False])
    err = np.array([0.01, np.nan, 0.01, 0.0])  # NaN error, then a zero error
    assert list(E.usable_mask(flux, err, np.zeros(4, dtype=int))) == [
        False, False, True, False]
    # One rule at a time, so a failure says which one fired.
    assert not E.usable_mask(flux, np.full(4, 0.01), np.zeros(4, dtype=int))[0]
    assert not E.usable_mask(np.ones(4), err, np.zeros(4, dtype=int))[1]
    assert not E.usable_mask(np.ones(4), err, np.zeros(4, dtype=int))[3]


def test_usable_mask_rejects_mismatched_lengths():
    with raises("differ in length"):
        E.usable_mask(np.ones(4), np.ones(3), np.zeros(4, dtype=int))


def test_usable_mask_rejects_non_integer_quality():
    with raises("integers"):
        E.usable_mask(np.ones(3), np.ones(3), np.zeros(3))


def test_usable_mask_rejects_a_negative_bitmask():
    with raises("non-negative"):
        E.usable_mask(np.ones(3), np.ones(3), np.zeros(3, dtype=int), bitmask=-1)


def test_quality_report_counts_every_exclusion():
    flux = np.array([1.0, np.nan, 1.0, 1.0])
    err = np.array([0.01, 0.01, 0.01, 0.01])
    quality = np.array([0, 0, 1, 4096])
    report = E.quality_report(flux, err, quality)
    assert report["n_cadences"] == 4
    assert report["n_no_finite_flux"] == 1
    assert report["n_flagged"] == 1, report["n_flagged"]
    assert report["n_flagged_and_finite"] == 1
    assert report["n_usable"] == 2, report["n_usable"]
    assert report["flags"]["1"]["in_default_mask"] is True
    assert report["flags"]["4096"]["in_default_mask"] is False


# --------------------------------------------------------------------------- #
# the fold
# --------------------------------------------------------------------------- #

def test_transit_centers_cover_the_data_and_are_periodic():
    time = np.linspace(T0, T0 + 5 * PERIOD, 100)
    centres = E.transit_centers(time, T0, PERIOD, 0.0)
    assert centres.min() <= time.min() and centres.max() >= time.max()
    assert np.allclose(np.diff(centres), PERIOD)
    with raises("positive"):
        E.transit_centers(time, T0, 0.0)


def test_box_depth_recovers_an_injected_depth():
    s = series()
    got = E.box_depth(s, T0, PERIOD, DURATION, 0.0)
    assert abs(-got["depth_pct"] - DEPTH * 100) < 0.05, got
    assert got["snr"] < -5.0, got  # a dip is a negative depth
    assert got["n_in"] > 500, got


def test_box_depth_recovers_the_injected_phase_offset():
    # 0.09 d = 130 min, i.e. outside the 2.5-duration baseline annulus: a
    # transit that sits inside its own baseline is a different test.
    s = series(offset=0.09)
    at_zero = E.box_depth(s, T0, PERIOD, DURATION, 0.0)
    at_truth = E.box_depth(s, T0, PERIOD, DURATION, 0.09)
    assert abs(at_zero["depth_pct"]) < 3 * at_zero["depth_err_pct"], at_zero
    assert abs(-at_truth["depth_pct"] - DEPTH * 100) < 0.05, at_truth


def test_box_depth_rejects_a_duration_outside_the_period():
    s = series()
    with raises("must lie in"):
        E.box_depth(s, T0, PERIOD, 0.0)
    with raises("must lie in"):
        E.box_depth(s, T0, PERIOD, PERIOD * 2)


def test_box_depth_rejects_a_baseline_that_would_swallow_the_next_transit():
    s = series()
    # A period short enough that the annulus of one transit reaches the next.
    with raises("overlap the next transit"):
        E.box_depth(s, T0, 0.05, 0.02, 0.0, baseline=3.5, guard=2.5)


def test_box_depth_rejects_a_guard_inside_the_transit():
    s = series()
    with raises("guard"):
        E.box_depth(s, T0, PERIOD, DURATION, 0.0, baseline=3.5, guard=0.4)
    with raises("must exceed the guard"):
        E.box_depth(s, T0, PERIOD, DURATION, 0.0, baseline=2.0, guard=2.5)


def test_weighted_series_rejects_a_nonpositive_error():
    with raises("positive error"):
        E.WeightedSeries(np.arange(3.0), np.ones(3), np.array([0.1, 0.0, 0.1]))


def test_epoch_scan_finds_the_injected_phase():
    s = series(offset=0.09)  # 129.6 min
    scan = E.epoch_scan(s, T0, PERIOD, DURATION, step_min=2.0)
    best = scan["best"]
    assert abs(best["offset_min"] - 0.09 * 1440) < 4.0, best
    assert abs(-best["depth_pct"] - DEPTH * 100) < 0.1, best
    assert best["significance"] > 10.0, best
    assert scan["n_trials"] == len(scan["offsets_min"]) == len(scan["depths_pct"])


def test_epoch_scan_at_the_wrong_phase_is_not_a_detection():
    """The claim the evidence rests on: a displaced phase looks like no transit."""
    s = series(offset=0.09)
    at_zero = E.box_depth(s, T0, PERIOD, DURATION, 0.0)
    assert abs(at_zero["snr"]) < 3.0, at_zero


def test_epoch_scan_rejects_a_nonpositive_step():
    with raises("step must be positive"):
        E.epoch_scan(series(), T0, PERIOD, DURATION, step_min=0.0)


def test_propagate_epoch_error_matches_the_analytic_formula():
    got = E.propagate_epoch_error(3e-6, 6e-6, np.array([0, 100, 1911]))
    want = np.hypot(np.array([0, 100, 1911]) * 6e-6, 3e-6)
    assert np.allclose(got, want)
    assert abs(got[0] - 3e-6) < 1e-15  # at the reference epoch only sigma_T0 remains
    with raises("non-negative"):
        E.propagate_epoch_error(-1e-6, 6e-6, np.array([1]))


# --------------------------------------------------------------------------- #
# the naive fold it is compared against
# --------------------------------------------------------------------------- #

def test_naive_fold_bin_width_exceeds_the_transit():
    t, f, _ = synthetic()
    naive = E.naive_fold(t, f, PERIOD, T0, DURATION, n_bins=20, decimate=1)
    assert naive["bin_width_min"] > 3 * DURATION * 1440, naive["bin_width_min"]
    assert naive["transit_fraction_of_bin"] < 0.5, naive["transit_fraction_of_bin"]


def test_naive_fold_dilutes_a_transit_shorter_than_its_bins():
    """The dilution is structural, so it shows even on a clean synthetic curve."""
    t, f, _ = synthetic(depth=DEPTH)
    naive = E.naive_fold(t, f, PERIOD, T0, DURATION, n_bins=20, decimate=1)
    # The transit sits in bin 0; the bin shows at most the transit fraction of
    # the depth it contains, i.e. well under half of it.
    assert -naive["transit_bin_depth_pct"] < 0.5 * DEPTH * 100, naive["transit_bin_depth_pct"]
    assert -naive["transit_bin_depth_pct"] > 0.1 * DEPTH * 100, naive["transit_bin_depth_pct"]


def test_naive_fold_rejects_degenerate_arguments():
    t, f, _ = synthetic()
    with raises("n_bins"):
        E.naive_fold(t, f, PERIOD, T0, DURATION, n_bins=1)
    with raises("decimate"):
        E.naive_fold(t, f, PERIOD, T0, DURATION, decimate=0)
    with raises("must lie in"):
        E.naive_fold(t, f, PERIOD, T0, DURATION * 0.0)


# --------------------------------------------------------------------------- #
# the ephemeris
# --------------------------------------------------------------------------- #

def test_load_ephemeris_reads_the_archive_row():
    eph = E.load_ephemeris("TRAPPIST-1 b")
    assert abs(eph["period_d"] - 1.510826) < 1e-9, eph
    assert abs(eph["t0_bjd"] - 2457322.514193) < 1e-6, eph
    assert eph["t0_err_d"] > 0 and eph["period_err_d"] > 0
    assert abs(eph["duration_h"] - 0.601) < 1e-9, eph
    assert abs(eph["published_depth_pct"] - 0.7378) < 1e-9, eph
    # The BJD -> BTJD conversion is what a fold gets wrong by 2 457 000 days.
    assert 0 < eph["t0_bjd"] - 2457000 < 1e4


def test_load_ephemeris_refuses_an_unknown_planet():
    with raises("not a row"):
        E.load_ephemeris("TRAPPIST-1 z")


def test_load_ephemeris_refuses_two_files_that_disagree():
    import tempfile

    from astropy.table import Table

    with tempfile.TemporaryDirectory() as tmp:
        other = pathlib.Path(tmp) / "other.ecsv"
        table = Table.read(E.PSCOMP)
        table["pl_orbper"][table["pl_name"] == "TRAPPIST-1 b"] = 1.6
        table.write(other, format="ascii.ecsv")
        with raises("disagree on pl_orbper"):
            E.load_ephemeris("TRAPPIST-1 b", pscomp=other)


# --------------------------------------------------------------------------- #
# the BLS diagnostic and the noise report
# --------------------------------------------------------------------------- #

def test_bls_diagnostic_recovers_an_injected_period():
    t, f, e = synthetic(depth=0.02, days=25.0)
    got = E.bls_diagnostic(t, f, e, PERIOD * 0.95, PERIOD * 1.05, [0.5, 0.75],
                           n_periods=400)
    assert abs(got["best"]["period_d"] - PERIOD) < 0.005, got["best"]
    assert got["best"]["depth_pct"] > 1.0, got["best"]


def test_noise_report_separates_the_cadence_scale_from_the_transit_scale():
    """The factor that decides whether averaging down is allowed."""
    t, f, e = synthetic(scatter=0.01)
    fine = E.noise_report(t, f, e, 2.0)
    coarse = E.noise_report(t, f, e, DURATION * 1440.0)
    assert fine["bin_minutes"] == 2.0 and coarse["bin_minutes"] > 30
    # White noise: both scales sit near the photon scatter.
    assert 0.5 < fine["correlated_noise_factor"] < 2.0, fine
    assert 0.5 < coarse["correlated_noise_factor"] < 2.0, coarse
    with raises("positive"):
        E.noise_report(t, f, e, 0.0)


# --------------------------------------------------------------------------- #
# determinism
# --------------------------------------------------------------------------- #

def test_the_module_reads_no_clock():
    """Byte-identical evidence between runs needs an absent wall clock."""
    source = (HERE.parent / "scripts" / "evaluate_trappist1_fold.py").read_text()
    for forbidden in ("datetime", "utcnow", "time.time(", "now()"):
        assert forbidden not in source, f"{forbidden!r} would break determinism"


def test_round_and_dump_are_stable():
    payload = {"b": 1.23456789, "a": [1.0 / 3.0, {"c": 2.0e-7}]}
    first = json.dumps(E._round(payload), indent=2, sort_keys=True)
    second = json.dumps(E._round(payload), indent=2, sort_keys=True)
    assert first == second
    assert "0.333333" in first, first


def test_render_markdown_is_stable_and_carries_the_numbers():
    payload = {
        "quality": {"n_cadences": 10, "n_no_finite_flux": 2, "n_flagged": 1,
                    "n_flagged_and_finite": 1, "n_usable": 7, "bitmask": 17087,
                    "flags": {}},
        "ephemeris": {"period_d": 1.5, "period_err_d": 6e-6, "t0_bjd": 2457000.0,
                      "t0_btjd": 0.0, "t0_err_d": 3e-6, "duration_h": 0.6,
                      "published_depth_pct": 0.7, "n_cycles_in_sector": 16,
                      "cycle_index_range": [1911.0, 1926.0],
                      "epoch_error_at_sector_min": 16.6,
                      "epoch_error_ratio_to_duration": 0.46},
        "fold_at_archive_ephemeris": {"depth_pct": 0.15, "depth_err_pct": 0.11,
                                      "snr": 1.3, "n_in": 1400, "n_out": 2100},
        "naive_fold_20_bins": {"bin_width_min": 108.8, "transit_fraction_of_bin": 0.33,
                               "range_pct": 1.46},
        "epoch_scan": {"n_trials": 1088, "step_min": 2.0,
                       "guard_durations": 0.6, "baseline_durations": 2.5,
                       "best": {"significance": 8.5, "significance_after_trials": 7.7}},
        "bls": {"near_catalog": {"best": {"period_d": 1.51, "duration_h": 0.5,
                                          "depth_pct": 0.9, "depth_err_pct": 0.1,
                                          "snr": 9.0, "transit_time_btjd": 3209.8}},
                "blind_1_20d": {"best": {"period_d": 8.8, "duration_h": 1.5,
                                         "depth_pct": 1.0, "depth_err_pct": 0.1,
                                         "snr": 9.0, "transit_time_btjd": 3213.2}}},
        "cross_check_sap": {"column": "sap_flux", "n_usable": 1000,
                            "at_archive_ephemeris": {"depth_pct": 0.19,
                                                     "depth_err_pct": 0.1},
                            "best": {"offset_min": 154.2, "depth_pct": -0.9,
                                     "depth_err_pct": 0.1, "significance": 8.5}},
        "annulus_check": {"far_guard_durations": 2.5, "far_baseline_durations": 3.5,
                          "far_top_candidates": [
                              {"offset_min": 688.2, "significance": 8.2},
                              {"offset_min": 436.2, "significance": 8.2},
                              {"offset_min": 706.2, "significance": 7.9}],
                          "near_top_significance": 8.5,
                          "near_next_significance": 5.6},
        "noise": {"fine": {"bin_minutes": 2.0, "n_bins": 100,
                           "robust_scatter_pct": 1.4, "photon_scatter_pct": 1.3,
                           "correlated_noise_factor": 1.06},
                  "transit_scale": {"bin_minutes": 36.0, "n_bins": 10,
                                    "robust_scatter_pct": 0.45,
                                    "photon_scatter_pct": 0.32,
                                    "correlated_noise_factor": 1.43},
                  "flare": {}},
        "inputs": {"fits": {"name": "x.fits", "bytes": 1, "sha256": "abc"},
                   "ephemeris": {"file": "e.ecsv"}},
        "conclusion": {"naive_fold_is_a_measurement": False,
                       "phase_offset_min": 154.2, "phase_offset_in_cycles": 0.07,
                       "phase_offset_vs_formal_epoch_sigma": 9.3,
                       "recovered_depth_pct": 0.97, "recovered_depth_err_pct": 0.11,
                       "published_depth_pct": 0.7378, "difference_sigma": 2.1,
                       "valid_transit_recovery_possible": True,
                       "period_correction_implied_s": 4.8,
                       "period_correction_in_archive_sigmas": 9.3,
                       "correlated_noise_factor_at_transit_scale": 1.43},
    }
    first = E.render_markdown(payload)
    second = E.render_markdown(payload)
    assert first == second
    assert "154.2 min" in first, first[:400]
    assert "Yes" in first


# --------------------------------------------------------------------------- #
# the real product
# --------------------------------------------------------------------------- #

def test_real_product_shows_the_phase_offset():
    """Runs only when the real download is on disk; that is the science check."""
    fits_path = E.F.product_path(E.TARGET)
    if not fits_path.is_file():
        print("         (skipped: no downloaded product)")
        return
    import lightkurve as lk

    from lightkurve.utils import TessQualityFlags

    eph = E.load_ephemeris(E.PLANET)
    period = eph["period_d"]
    duration = eph["duration_h"] / 24.0

    lc = lk.read(str(fits_path))
    time = np.asarray(lc.time.value, dtype=float)
    flux = np.asarray(np.ma.filled(lc.flux, np.nan), dtype=float)
    err = np.asarray(np.ma.filled(lc.flux_err, np.nan), dtype=float)
    quality = np.asarray(lc["quality"])
    mask = E.usable_mask(flux, err, quality)
    level = float(np.median(flux[mask]))
    series = E.WeightedSeries(time[mask], flux[mask] / level, err[mask] / level)
    t0 = eph["t0_bjd"] - float(lc.meta["BJDREFI"])

    at_archive = E.box_depth(series, t0, period, duration, 0.0)
    assert abs(at_archive["snr"]) < 5.0, (
        f"the archive ephemeris is supposed to miss the transit, got {at_archive}")

    scan = E.epoch_scan(series, t0, period, duration, step_min=10.0)
    best = scan["best"]
    assert abs(best["offset_min"] - 154.2) < 20.0, best
    assert best["significance_after_trials"] > 5.0, best
    assert abs(-best["depth_pct"] - eph["published_depth_pct"]) < 0.5, (
        f"recovered {-best['depth_pct']:.3f} % vs published "
        f"{eph['published_depth_pct']:.3f} %")

    # The same fold on the other reduction of the same pixels.
    sap = np.asarray(np.ma.filled(lc["sap_flux"], np.nan), dtype=float)
    sap_err = np.asarray(np.ma.filled(lc["sap_flux_err"], np.nan), dtype=float)
    sap_mask = E.usable_mask(sap, sap_err, quality)
    sap_level = float(np.median(sap[sap_mask]))
    sap_series = E.WeightedSeries(time[sap_mask], sap[sap_mask] / sap_level,
                                  sap_err[sap_mask] / sap_level)
    sap_best = E.epoch_scan(sap_series, t0, period, duration, step_min=10.0)["best"]
    assert abs(sap_best["offset_min"] - best["offset_min"]) < 20.0, (
        f"PDC and SAP disagree on the phase: {best} vs {sap_best}")
    assert abs(sap_best["significance"]) > 5.0, sap_best


def test_recorded_evidence_matches_its_own_method():
    """The committed JSON must be reproducible from the committed script's rules."""
    path = E.EVIDENCE_DIR / E.JSON_NAME
    if not path.is_file():
        print("         (skipped: no recorded evidence)")
        return
    payload = json.loads(path.read_text())
    assert payload["quality"]["bitmask"] == E.QUALITY_BITMASK
    assert payload["quality"]["n_usable"] <= payload["quality"]["n_cadences"]
    assert payload["conclusion"]["phase_offset_min"] == payload["epoch_scan"]["best"]["offset_min"]
    # No wall clock in the file: that is what makes a diff meaningful.
    text = path.read_text()
    for forbidden in ("retrieved_utc", "generated", "timestamp"):
        assert forbidden not in text, forbidden
    # The report is generated from the payload, so it must agree with it.
    markdown = (E.EVIDENCE_DIR / E.MD_NAME).read_text()
    assert f"{payload['conclusion']['phase_offset_min']:+.1f} min" in markdown


if __name__ == "__main__":
    failures = 0
    for name, fn in sorted(globals().items()):
        if not name.startswith("test_") or not callable(fn):
            continue
        try:
            fn()
            print(f"  [OK]   {name}")
        except AssertionError as exc:
            failures += 1
            print(f"  [FAIL] {name}\n         {exc}")
        except Exception as exc:  # noqa: BLE001 - a crash is a failure, not a skip
            failures += 1
            print(f"  [ERROR] {name}\n         {type(exc).__name__}: {exc}")
    print()
    if failures:
        print(f"{failures} test(s) FAILED")
        raise SystemExit(1)
    print("all fold-evaluation tests passed")
