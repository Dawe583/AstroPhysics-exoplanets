"""Tests for the TESS/lightkurve download path.

Run with:

    ~/Developer/AstroPhysics/.venv/bin/python exoplanets/tests/test_tess_download.py

Plain script, no pytest: the workspace venv does not ship pytest and
tests/test_trajectory.py already runs this way.

The download itself needs the network, so it is NOT tested here. What is
tested is everything around it that can be wrong without the network: the
summary numbers, the provenance sidecar, the target allow-list, and -- when a
real product has already been downloaded -- that the cached file still parses
and still matches its own provenance. A download whose sidecar disagrees with
the file is a file nobody can cite.
"""

from __future__ import annotations

import contextlib
import json
import pathlib
import sys
import tempfile

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent / "scripts"))

import fetch_tess as F  # noqa: E402


@contextlib.contextmanager
def raises(match: str, exc_type=ValueError):
    try:
        yield
    except exc_type as exc:
        assert match in str(exc), f"expected {match!r} in {exc!r}"
    else:
        raise AssertionError(f"no {exc_type.__name__} mentioning {match!r}")


def synthetic_lightcurve():
    """A LightCurve with known answers, so the summary can be checked by hand."""
    import lightkurve as lk

    time = np.linspace(1325.0, 1352.0, 100)  # 27 days, one TESS sector
    flux = np.ones(100) - 0.01 * (np.abs(time - 1338.5) < 0.1)
    return lk.LightCurve(time=time, flux=flux)


def test_summary_reports_the_numbers_it_downloaded():
    summary = F.summarise(synthetic_lightcurve())
    assert summary["n_points"] == 100, summary["n_points"]
    assert abs(summary["time_span_days"] - 27.0) < 1e-9, summary["time_span_days"]
    # 99 out-of-transit points at 1.0, one at 0.99 -> median is 1.0, not the mean.
    assert abs(summary["median_flux"] - 1.0) < 1e-12, summary["median_flux"]
    assert summary["time_unit"] == "d", summary["time_unit"]


def test_summary_refuses_a_time_axis_that_is_not_in_days():
    """A 'unix' time axis is seconds: the span would be wrong by 86400.

    A real LightCurve normalises time to jd/btjd on assignment, so the guard is
    exercised through the interface summarise actually reads.
    """
    from astropy.time import Time

    lc = synthetic_lightcurve()

    class Curve:
        time = Time(lc.time.value * 86400.0, format="unix")
        flux = lc.flux

    with raises("days"):
        F.summarise(Curve())


def test_summary_counts_only_finite_flux():
    lc = synthetic_lightcurve()
    lc.flux[0] = np.nan
    lc.flux[1] = np.nan
    assert F.summarise(lc)["n_points"] == 98, F.summarise(lc)["n_points"]


def test_summary_separates_the_total_cadence_span_from_the_finite_flux_span():
    """Downlink gaps live inside the observation: the two spans are not one number."""
    lc = synthetic_lightcurve()
    lc.flux[0] = np.nan
    lc.flux[-1] = np.nan
    summary = F.summarise(lc)
    assert summary["n_cadences"] == 100, summary["n_cadences"]
    assert summary["n_points"] == 98, summary["n_points"]
    assert abs(summary["time_span_total_days"] - 27.0) < 1e-9, summary
    assert summary["time_span_days"] < summary["time_span_total_days"], summary


def test_summary_ignores_a_masked_cell_that_holds_a_finite_number():
    """A masked cell is not data, even when the bytes behind it are a number."""
    from astropy.time import Time

    data = np.full(10, 2.0)
    data[0] = 100.0  # a finite value that must not reach the median

    class Curve:
        time = Time(np.linspace(0.0, 9.0, 10), format="btjd")
        flux = np.ma.MaskedArray(data, mask=[True] + [False] * 9)

    summary = F.summarise(Curve())
    assert summary["n_points"] == 9, summary["n_points"]
    assert summary["n_cadences"] == 10, summary["n_cadences"]
    assert abs(summary["median_flux"] - 2.0) < 1e-12, summary["median_flux"]


def test_summary_refuses_a_curve_with_no_usable_flux():
    from astropy.time import Time

    class Curve:
        time = Time(np.linspace(0.0, 9.0, 10), format="btjd")
        flux = np.ma.MaskedArray(np.ones(10), mask=True)

    with raises("no finite flux"):
        F.summarise(Curve())


def test_a_failed_download_is_a_clear_error_not_an_index_error():
    with raises("download_all returned no light curve", RuntimeError):
        F.first_curve([], "191170040")
    with raises("download_all returned no light curve", RuntimeError):
        F.first_curve([None], "191170040")


def test_unknown_target_is_rejected_before_the_network():
    with raises("unknown target"):
        F.check_target("Betelgeuse")


def test_target_allow_list_covers_the_approved_systems():
    assert "TRAPPIST-1" in F.TARGETS, sorted(F.TARGETS)
    assert "L 98-59" in F.TARGETS, sorted(F.TARGETS)


def test_provenance_round_trips_atomically():
    with tempfile.TemporaryDirectory() as tmp:
        path = pathlib.Path(tmp) / "evidence.json"
        F.write_provenance(path, {"target": "TRAPPIST-1", "obsid": 123})
        assert json.loads(path.read_text())["obsid"] == 123
        assert not path.with_name("evidence.json.part").exists()


def test_sha256_matches_a_known_digest():
    with tempfile.TemporaryDirectory() as tmp:
        path = pathlib.Path(tmp) / "blob"
        path.write_bytes(b"abc")
        assert F.sha256_of(path) == (
            "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad")


def test_product_paths_stay_inside_the_owned_tree():
    for target in F.TARGETS:
        for path in (F.product_path(target), F.evidence_path(target)):
            assert F.DATA_ROOT in path.parents, path


def test_downloaded_product_matches_its_provenance():
    """Runs only when a real download is on disk; that is the citation check."""
    found = sorted(F.DATA_ROOT.glob("*.fits"))
    if not found:
        print("         (skipped: no downloaded product yet)")
        return
    import lightkurve as lk

    for fits_path in found:
        evidence = json.loads(fits_path.with_suffix(".json").read_text())
        lc = lk.read(str(fits_path))
        assert evidence["fits"] == fits_path.name, evidence["fits"]
        # The sidecar claims a digest and a size for this exact file.
        assert evidence["sha256"] == F.sha256_of(fits_path), (
            f"{fits_path.name}: sha256 does not describe the file on disk")
        assert evidence["fits_bytes"] == fits_path.stat().st_size, (
            f"{evidence['fits_bytes']} claimed vs {fits_path.stat().st_size}")
        # Masked and NaN both mean unusable; count them the way the file does.
        raw = getattr(lc.flux, "value", lc.flux)
        data = np.ma.getdata(raw)
        usable = np.isfinite(data) & ~np.ma.getmaskarray(raw)
        times = np.asarray(lc.time.value)
        assert evidence["n_points"] == int(usable.sum()), (
            f"{evidence['n_points']} claimed vs {int(usable.sum())} usable "
            f"in {fits_path.name}")
        assert evidence["n_cadences"] == len(times), (
            f"{evidence['n_cadences']} claimed vs {len(times)} cadences")
        assert evidence["time_unit"] == "d", evidence["time_unit"]
        # The finite-flux span and the full cadence span are different numbers.
        assert abs(evidence["time_span_days"]
                   - float(times[usable].max() - times[usable].min())) < 1e-6, (
            evidence["time_span_days"])
        assert abs(evidence["time_span_total_days"]
                   - float(times.max() - times.min())) < 1e-6, (
            evidence["time_span_total_days"])
        assert abs(evidence["median_flux"] - float(np.median(data[usable]))) < 1e-6, (
            evidence["median_flux"])
        # BTJD is a fact about SPOC products, checkable only on the real file.
        assert evidence["time_format"] == "btjd", evidence["time_format"]
        assert np.all(np.diff(times) >= 0), (
            f"{fits_path.name}: time must be monotonic")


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
    print()
    if failures:
        print(f"{failures} test(s) FAILED")
        raise SystemExit(1)
    print("all TESS download tests passed")
