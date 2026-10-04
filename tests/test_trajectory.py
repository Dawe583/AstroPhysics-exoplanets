"""Tests for the Proxima Centauri b trajectory inputs.

Run with:

    ~/Developer/AstroPhysics/.venv/bin/python exoplanets/tests/test_trajectory.py

These are behaviour tests, not import checks. Each one asserts something that
would be false if the physics or the units were wrong, and the first one exists
because that exact bug happened and produced plausible-looking output.
"""

from __future__ import annotations

import math
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent / "src"))

from astropy import constants as const  # noqa: E402

from trajectory import system as S  # noqa: E402

G_SI = const.G.to_value("m3 / (kg s2)")
M_EARTH_KG = const.M_earth.to_value("kg")
R_EARTH_M = const.R_earth.to_value("m")


# ---------------------------------------------------------------------------
# The bug this file starts from
# ---------------------------------------------------------------------------
def test_capture_dv_grows_with_arrival_speed():
    r"""Capture delta-v must increase with arrival speed.

    The first implementation of ``capture_dv_km_s`` added $v_\infty^2$ in
    km^2/s^2 to $2GM_p/R_p$ in m^2/s^2. The second term became negligible and
    the function returned 3.3302 km/s at $v_\infty = 5$ and 3.3303 km/s at
    $v_\infty = 29.78$ -- a 30 m/s spread across a factor of six in arrival
    speed, and entirely an artefact of the units.
    """
    speeds = [1.0, 5.0, 10.0, 20.0, 30.0, 40.0]
    dvs = [S.capture_dv_km_s(v) for v in speeds]

    for i in range(len(dvs) - 1):
        assert dvs[i + 1] > dvs[i], (
            f"capture delta-v must increase with arrival speed: {dvs}"
        )

    # The spread has to be large. Six times the arrival speed cannot leave the
    # capture cost nearly unchanged.
    assert dvs[-1] / dvs[0] > 4.0, (
        f"capture delta-v ratio {dvs[-1] / dvs[0]:.3f} is too small to be "
        f"physical; check the units inside capture_dv_km_s"
    )


def test_capture_dv_matches_closed_form_at_zero_infinity_speed():
    r"""At $v_\infty = 0$ the capture delta-v is $v_{\mathrm{esc}}(1 - 1/\sqrt{2})$."""
    v_esc = S.planet_escape_km_s()
    expected = v_esc * (1.0 - 1.0 / math.sqrt(2.0))
    assert math.isclose(S.capture_dv_km_s(0.0), expected, rel_tol=1e-9), (
        f"capture dv at v_inf=0 gave {S.capture_dv_km_s(0.0)}, "
        f"closed form gives {expected}"
    )


def test_capture_dv_limiting_behaviour_is_asymptotic():
    r"""For $v_\infty \gg v_{\mathrm{esc}}$, $\Delta v \to v_\infty$."""
    v_esc = S.planet_escape_km_s()
    v_inf = 50 * v_esc
    dv = S.capture_dv_km_s(v_inf)
    assert dv < v_inf, "delta-v cannot exceed the arrival speed at large v_inf"
    assert abs(dv - v_inf) / v_inf < 0.1, "delta-v should approach v_inf"


# ---------------------------------------------------------------------------
# Escape speed, against an independent route
# ---------------------------------------------------------------------------
def test_escape_speed_cross_checks_against_explicit_newton():
    r"""$v_{\mathrm{esc}}$ must match a from-scratch computation of $GM_p$.

    The cross-check rebuilds $\mu$ from Newton's law with an explicit
    metre-and-kilogram budget rather than reading the same expression the
    module uses. Two engines agreeing is not proof; two *different*
    computations agreeing is worth something.
    """
    m_kg = S.PROXIMA_B["M_mearth"].value * M_EARTH_KG
    mu_independent = G_SI * m_kg

    # Agree to the precision of G's own published digits.
    rel = abs(S.planet_gm_m3s2() - mu_independent) / S.planet_gm_m3s2()
    assert rel < 1e-3, (
        f"mu from module {S.planet_gm_m3s2():.6e}, from explicit G "
        f"{mu_independent:.6e}, relative difference {rel:.3e}"
    )

    r_m = S.PROXIMA_B["R_rearth"].value * R_EARTH_M
    v_esc_independent = math.sqrt(2 * mu_independent / r_m)
    rel_v = abs(S.planet_escape_m_s() - v_esc_independent) / v_esc_independent
    assert rel_v < 1e-3, f"escape speeds differ by {rel_v:.3e}"


def test_escape_speed_is_earth_like():
    """A 1.055 M_earth planet at 1.02 R_earth must escape near Earth's speed."""
    v_earth_kms = math.sqrt(2 * G_SI * M_EARTH_KG / R_EARTH_M) / 1000.0
    v_esc = S.planet_escape_km_s()
    rel = abs(v_esc - v_earth_kms) / v_earth_kms
    assert rel < 0.05, (
        f"escape speed {v_esc:.4f} km/s is not within 5 % of Earth's "
        f"{v_earth_kms:.4f} km/s (relative difference {rel:.4f})"
    )


# ---------------------------------------------------------------------------
# Distance
# ---------------------------------------------------------------------------
def test_distance_is_consistent_with_the_parallax():
    r"""$d = 1/\pi$ must reproduce the quoted 1.30119 pc from 768.5 mas."""
    from_parallax = 1000.0 / S.PROXIMA["parallax_mas"].value
    quoted = S.PROXIMA["distance_pc"].value
    rel = abs(from_parallax - quoted) / quoted
    assert rel < 0.005, (
        f"1/parallax gives {from_parallax:.5f} pc, archive quotes {quoted:.5f} pc"
    )


def test_distance_in_au_and_ly_are_right():
    """Proxima is about 2.7e5 AU away -- four light years, not four AU."""
    au = S.system_distance_km() / S.AU_KM
    assert 2.5e5 < au < 2.8e5, f"distance {au:.0f} AU is implausible"
    ly = S.system_distance_km() / (S.C_KM_S * 365.25 * 86400.0)
    assert abs(ly - 4.24) < 0.05, f"distance {ly:.3f} ly should be about 4.24 ly"


# ---------------------------------------------------------------------------
# Provenance discipline
# ---------------------------------------------------------------------------
def test_absent_fields_stay_absent():
    """Fields the archive does not carry must read None, not a plausible number."""
    assert S.PROXIMA["metallicity_dex"].value is None
    assert S.PROXIMA["age_gyr"].value is None
    assert S.PROXIMA_B["omega_deg"].value is None


def test_eccentricity_is_flagged_as_errorless():
    """e = 0.0 with no error bar is an assumption, and the record must say so."""
    e = S.PROXIMA_B["e"]
    assert e.value == 0.0
    assert e.error is None, "if an error bar ever appears this test must be revisited"
    assert "no error bar" in e.source


def test_every_quantity_carries_a_source_and_a_unit():
    """A number without provenance is a number nobody can check."""
    for block in (S.PROXIMA, S.PROXIMA_B):
        for name, item in block.items():
            assert item.source, f"{name} has no source tag"
            assert item.unit or item.value is None, f"{name} has a value but no unit"


def test_systemic_radial_velocity_is_present_and_flagged():
    """It is masked in the archive, so its source must name SIMBAD."""
    rv = S.PROXIMA["radial_velocity_kms"]
    assert rv.value is not None, "systemic radial velocity is needed to aim"
    assert "SIMBAD" in rv.source, f"source should say where it came from: {rv.source}"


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
    print("all trajectory tests passed")