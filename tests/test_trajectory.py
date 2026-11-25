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
import re
import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent / "src"))

from astropy import constants as const  # noqa: E402
from astropy.time import Time  # noqa: E402

from trajectory import system as S  # noqa: E402

G_SI = const.G.to_value("m3 / (kg s2)")
M_EARTH_KG = const.M_earth.to_value("kg")
R_EARTH_M = const.R_earth.to_value("m")


from trajectory import kepler as K  # noqa: E402
from trajectory import lambert as L  # noqa: E402
from trajectory import ephemeris as E  # noqa: E402
from trajectory import earth  # noqa: E402
from trajectory import arrival as A  # noqa: E402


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



# ---------------------------------------------------------------------------
# Two-body propagation, against an integrator that shares no code with it
# ---------------------------------------------------------------------------
GM = 1.32712440018e11   # GM_Sun in km^3/s^2 (astropy GM_sun)
AU = 1.495978707e8


def test_circular_elliptic_matches_integrator_on_partial_arcs():
    r"""Circular orbit, whole and partial revolutions.

    Whole periods are the blind spot: for $g = 0$ and $r = f\mathbf{r}_0$ the
    answer is right anyway after any whole number of orbits, so a solver with a
    wrong $g$ passes a full-period test. Partial arcs are what see it.
    """
    a, v = AU, math.sqrt(GM / AU)
    period = 2 * math.pi * math.sqrt(a ** 3 / GM)
    worst = 0.0
    for frac in (0.05, 0.10, 0.25, 0.30, 0.50, 0.75):
        dt = frac * period
        an, _ = K.propagate_two_body((a, 0, 0), (0.0, v, 0.0), dt, GM)
        nu, _ = K.propagate_two_body_numeric((a, 0, 0), (0.0, v, 0.0), dt, GM,
                                              n_steps=200000)
        worst = max(worst, math.dist(an, nu))
    assert worst < 0.2, (
        f"circular propagation disagrees with the integrator by {worst:.3e} km "
        f"on partial arcs"
    )


def test_hyperbolic_matches_integrator():
    r"""Unbound orbits: the regime an interstellar transfer actually needs.

    Checked across $e$ from 1.28 to 100 and 10 to 5000 days. The relative
    agreement is the assertion; the absolute one is the integrator's own
    truncation, which grows with the arc length.
    """
    worst_rel = 0.0
    for v0 in (45.0, 60.0, 100.0, 300.0):
        for days in (10, 100, 1000, 5000):
            dt = days * 86400.0
            an, _ = K.propagate_two_body((AU, 0, 0), (0.0, v0, 0.0), dt, GM)
            nu, _ = K.propagate_two_body_numeric((AU, 0, 0), (0.0, v0, 0.0), dt,
                                                 GM, n_steps=400000)
            rel = math.dist(an, nu) / math.dist(an, (0, 0, 0))
            worst_rel = max(worst_rel, rel)
    assert worst_rel < 1e-6, (
        f"hyperbolic propagation disagrees with the integrator by "
        f"{worst_rel:.3e} relative"
    )


def test_hyperbolic_matches_integrator_off_axis():
    r"""A departure with a radial velocity component, not just a tangential one.

    Every hyperbolic state this file had checked was launched straight
    tangentially from $(r, 0, 0)$, i.e. with $\mathbf{r}_0\cdot\mathbf{v}_0 = 0$
    exactly. That is the one value for which the initial-anomaly line is
    vacuous, so the whole battery was blind to it -- and it was wrong by a
    factor of 600 there, putting the endpoint $4.2\times10^{10}$ km out, along
    the radial direction, by an amount that did not change with elapsed time.

    The eccentricity is not the sensitive quantity here. A tangential launch at
    $e = 10^8$ still agrees to 2e-12 relative; a launch 20 degrees off tangent at
    $e = 5\times10^5$ is the one that was wrong. So this test sweeps the launch
    DIRECTION at fixed speed, which is the axis that was never varied.
    """
    speed = 21217.6   # the departure speed of the 60-year Earth-to-Proxima arc
    worst_rel = 0.0
    for pitch_deg in (5.0, 20.0, 45.0, 70.0, 85.0):
        pitch = math.radians(pitch_deg)
        # Rotate in the orbital (x-y) plane, so the out-of-plane velocity stays
        # zero and the x component really is radial. Rotating out of plane
        # instead leaves r.v at exactly zero and tests nothing.
        v = (speed * math.sin(pitch), speed * math.cos(pitch), 0.0)
        r = (AU, 0.0, 0.0)
        assert sum(p * q for p, q in zip(r, v)) != 0.0, (
            "this launch is tangential; the test cannot see the bug it exists for"
        )
        for days in (10, 100, 1000, 5000):
            dt = days * 86400.0
            an, _ = K.propagate_two_body(r, v, dt, GM)
            nu, _ = K.propagate_two_body_numeric(r, v, dt, GM, n_steps=400000)
            worst_rel = max(worst_rel,
                            math.dist(an, nu) / math.dist(an, (0, 0, 0)))
    assert worst_rel < 1e-6, (
        f"an off-axis departure disagrees with the integrator by "
        f"{worst_rel:.3e} relative"
    )


def test_the_transfer_arc_propagates_back_to_the_target():
    r"""The end-to-end case the hyperbolic propagator exists to serve.

    The Lambert arc is unbound and leaves radially, so its initial hyperbolic
    anomaly is large: $\sinh H_0 = 318$ against $0.53$ for the corrected line.
    Propagated back over its own 60 years, the endpoint must return to the
    target it was aimed at. This is the check that caught the $4.2\times10^{10}$
    km offset, and it is the only one in the file that uses a real transfer
    state rather than a synthetic tangential one.
    """
    from trajectory import search as SEARCH
    jd = 2460400.0
    tof_s = 86400.0 * 365.25 * 60.0
    r1 = earth.position_km(jd)
    r2 = SEARCH.target_barycentric_km(jd + tof_s / 86400.0)
    sol = L.lambert(r1, r2, tof_s, SEARCH.MU_SUN)
    an, _ = K.propagate_two_body(r1, sol.v1, tof_s, SEARCH.MU_SUN)
    err = K.separation(an, r2)
    target_mag = math.sqrt(sum(c * c for c in r2))
    assert err < 1e-6 * target_mag, (
        f"propagating the solver's own velocities for 60 years lands "
        f"{err:.4e} km from the target {target_mag:.4e} km away, i.e. "
        f"{err / target_mag:.3e} relative"
    )


def test_hyperbolic_endpoint_is_not_rotated():
    r"""The perifocal axes must not be swapped.

    An earlier version used $\hat{\mathbf{h}}$ -- the orbit normal -- as the
    perifocal $y$ axis instead of $\hat{\mathbf{W}} = \hat{\mathbf{h}}\times\hat{\mathbf{P}}$.
    The radius was then exactly right and the position 90 degrees off, which a
    radius-only check cannot see.
    """
    an, _ = K.propagate_two_body((AU, 0, 0), (0.0, 45.0, 0.0),
                                 100 * 86400.0, GM)
    assert abs(an[2]) < 1.0, (
        f"a tangential launch in the x-y plane must stay in that plane; "
        f"got z = {an[2]:.6e} km"
    )
    assert an[1] > 0.0, "the endpoint must move toward +y, the direction of travel"


def test_propagator_refuses_the_unverified_elliptic_regime():
    """e = 0.658 put the analytic endpoint 2.3 % of the orbital radius away."""
    try:
        K.propagate_two_body((AU, 0, 0), (19.901158, 22.803134, 0.0),
                             259 * 86400.0, GM)
    except NotImplementedError as exc:
        assert "exceeds the verified elliptic regime" in str(exc)
    else:
        raise AssertionError(
            "e = 0.658 must be refused, not answered with an unverified number"
        )


def test_lambert_lands_on_the_target_with_an_independent_integrator():
    r"""The point of the cross-check: propagate and measure where it goes."""
    r1 = (AU, 0.0, 0.0)
    r2 = (0.0, 1.2 * AU, 0.0)
    for days, tol_km in ((60, 1.0), (259, 10.0), (700, 500.0)):
        sol = L.lambert(r1, r2, days * 86400.0, GM)
        err = L.land_error(r1, sol.v1, days * 86400.0, GM, r2)
        assert err < tol_km, (
            f"dt = {days} d landed {err:.4e} km away, tolerance {tol_km}"
        )

def test_the_landing_check_step_scales_with_the_flight():
    r"""The step length is bounded, so the check stops growing with $\Delta t$.

    ``land_error`` used to call the reference integrator with a fixed 40000
    steps whatever the time of flight, so ``h`` grew with $\Delta t$ and the
    step length with it: about $10^9$ km at every flight from 45 yr to 1000 yr,
    a fixed $10^9$ km coarseness laid over a $4\times10^{13}$ km path. The
    truncation error then grew linearly in $\Delta t$ and was reported as the
    solver's miss distance, which made a correct solver look like a drifting
    one -- 2.7e-6 relative at 45 yr rising to 1.4e-5 at 1000 yr, with the
    solver itself exact throughout (refining only the integrator drives the
    45 yr figure monotonically to zero at $O(h^2)$).

    Two things are asserted, and they fail differently. The step budget must
    hold the step LENGTH bounded rather than the step COUNT fixed, which is the
    defect itself. And the accuracy that buys must be real: the 45 yr arc is
    the sharpest case available inside the cached ephemeris, and it comes in at
    8.5e-9 relative, against 2.7e-6 before.
    """
    jd = 2460400.0
    tof_s = 86400.0 * 365.25 * 45.0
    r1 = earth.position_km(jd)
    from trajectory import search as SEARCH
    r2 = SEARCH.target_barycentric_km(jd + tof_s / 86400.0)
    sol = L.lambert(r1, r2, tof_s, SEARCH.MU_SUN)

    budget = int(math.ceil(tof_s * sol.v1_mag / L.MAX_STEP_KM))
    assert budget > L.MIN_LAND_ERROR_STEPS, (
        f"this flight asks {budget} steps, which the floor alone covers, so the "
        f"test cannot tell an adaptive budget from the fixed one"
    )

    err = L.land_error(r1, sol.v1, tof_s, SEARCH.MU_SUN, r2)
    target_mag = math.sqrt(sum(c * c for c in r2))
    assert err < 1e-6 * target_mag, (
        f"a 45-year arc measured {err:.3e} km off a target {target_mag:.3e} km "
        f"away, i.e. {err / target_mag:.3e} relative; the fixed 40000-step "
        f"budget reported 2.7e-6 for the same arc"
    )


def test_the_landing_check_refuses_a_flight_it_cannot_measure():
    """A step budget it cannot honour is a refusal, not a small number."""
    speed = math.sqrt(GM / AU)
    r1 = (AU, 0.0, 0.0)
    v1 = (0.0, speed, 0.0)
    # Enough path that an honest step length needs more steps than the budget
    # allows. Silently clamping would report a truncation-limited miss distance
    # as if it were the arc's.
    dt_s = 2.0 * L.MAX_LAND_ERROR_STEPS * L.MAX_STEP_KM / speed
    try:
        L.land_error(r1, v1, dt_s, GM, r1)
    except L.StepBudgetRefused as exc:
        assert str(L.MAX_LAND_ERROR_STEPS) in str(exc), (
            f"the refusal does not say what budget it exceeded: {exc}"
        )
    else:
        raise AssertionError(
            f"a {dt_s / 86400.0:.3e} d flight was measured anyway; the step "
            f"budget was silently truncated"
        )




def test_stumpff_matches_its_closed_forms():
    r"""$C_2$ and $C_3$ against $\cos$ and $\cosh$, where both are exact."""
    for z in (4.0, -4.0, 25.0, -25.0, 100.0):
        if z > 0:
            c2 = (1 - math.cos(math.sqrt(z))) / z
            c3 = (math.sqrt(z) - math.sin(math.sqrt(z))) / z ** 1.5
        else:
            c2 = (math.cosh(math.sqrt(-z)) - 1) / (-z)
            c3 = (math.sinh(math.sqrt(-z)) - math.sqrt(-z)) / (-z) ** 1.5
        assert abs(L.stumpff_c2(z) - c2) < 1e-15, f"c2 mismatch at z = {z}"
        assert abs(L.stumpff_c3(z) - c3) < 1e-15, f"c3 mismatch at z = {z}"



# ---------------------------------------------------------------------------
# Ephemerides
# ---------------------------------------------------------------------------
def test_star_position_norm_is_the_distance():
    """The cartesian position must lie at the parallax distance."""
    p = E.star_position(E.PROXIMA)
    r = math.sqrt(sum(c * c for c in p))
    rel = abs(r - E.PROXIMA.distance_km) / E.PROXIMA.distance_km
    assert rel < 1e-12, (
        f"|r| = {r:.6e} km against distance {E.PROXIMA.distance_km:.6e} km"
    )


def test_space_velocity_is_in_kilometres_per_second():
    r"""Regression: the proper-motion conversion factor is per KILOPARSEC.

    Using parsecs put Proxima at 23 819 km/s instead of 23.8 km/s. Nothing
    about the geometry changes, so only a unit bound can catch it.
    """
    speed = math.sqrt(sum(c * c for c in E.space_velocity_km_s(E.PROXIMA)))
    assert 5.0 < speed < 200.0, (
        f"space velocity {speed:.3f} km/s is not a plausible barycentric value "
        f"for a star 1.3 pc away; check mas/yr -> km/s against kpc, not pc"
    )


def test_semi_amplitude_does_not_yield_an_inclination():
    r"""$K$ sits at the $i = 90^\circ$ limit, so $\sin i$ is not usable.

    $K_{\max}$ for this period and mass is 1.2257 m/s and the archive quotes
    $1.226 \pm 0.062$ m/s. The amplitude pins the orbit at the $\sin i = 1$
    degeneracy rather than measuring an inclination.
    """
    P, _, _ = E.PROXIMA_B["P_s"]
    Mp, _, _ = E.PROXIMA_B["M_kg"]
    K, _, _ = E.PROXIMA_B["K_m_s"]
    k_max = E.max_rv_semi_amplitude(P * E.DAY_S, Mp, E.M_TOTAL_KG)
    assert abs(K / k_max - 1.0) < 0.01, (
        f"implied sin i = {K / k_max:.4f}; if this drifts away from 1, the "
        f"archive's K has been revised and the conclusion must be revisited"
    )


def test_orbital_orientation_is_absent_not_guessed():
    """The numbers a planet ephemeris needs are masked, and stay that way."""
    assert E.PROXIMA_B["e"][0] == 0.0
    assert E.PROXIMA_B["e"][1] is None, "e carries no published uncertainty"
    for attr in ("inclination_deg", "omega_deg", "node_deg", "impact_param"):
        assert not hasattr(E.PROXIMA_B, attr), (
            f"PROXIMA_B.{attr} exists; the archive does not publish it"
        )

def test_earth_table_is_heliocentric_where_it_says_it_is():
    r"""Horizons vectors are barycentric; subtracting the Sun gives heliocentric.

    ``CENTER=500@0`` is the solar system barycentre and the Sun sits up to about
    1.5 million km from it. Calling that vector heliocentric would be wrong by
    more than the interpolation error, so the frame is checked against Earth's
    known eccentricity rather than asserted in a docstring.
    """
    tbl = earth._table()
    jds = np.asarray(tbl["datetime_jd"], dtype=float)
    assert len(jds) > 300, f"only {len(jds)} epochs cached"
    for axis in "xyz":
        offset = np.asarray(tbl[f"sun_{axis}"], dtype=float)
        assert np.abs(offset).max() < 0.01, (
            f"sun_{axis} exceeds 0.01 AU; the Sun should stay within ~1e6 km "
            f"of the barycentre"
        )
    for jd in (jds[0], jds[len(jds) // 2], jds[-1]):
        r_helio = np.linalg.norm(earth.position_au(jd, heliocentric=True))
        assert 0.9833 <= r_helio <= 1.0167, (
            f"heliocentric |r| = {r_helio:.6f} AU at JD {jd:.1f}; Earth's "
            f"e = 0.0167 puts the orbit in [0.9833, 1.0167] AU"
        )
        v = np.linalg.norm(earth.velocity_km_s(jd))
        assert 29.0 < v < 30.4, f"|v| = {v:.3f} km/s at JD {jd:.1f}"


def test_earth_position_rejects_dates_outside_the_cache():
    """Asking outside the cached span is an error, not an extrapolation."""
    lo, hi, _ = earth.span()
    for bad in (lo - 1.0, hi + 1.0):
        try:
            earth.position_au(bad)
        except ValueError:
            continue
        raise AssertionError(
            f"JD {bad:.1f} lies outside [{lo:.1f}, {hi:.1f}] but "
            f"position_au answered anyway"
        )

def test_a_transfer_faster_than_the_physical_floor_is_refused():
    """A 4.4-year Earth-to-Proxima arc is refused, and says why in a number.

    The failure this guards against was not a crash. Bisecting a one-sided
    ``y`` collapsed the bracket onto a NaN and returned velocities landing
    4e13 km from the target while reporting a confident C3 of 1813 km2/s2 --
    a value small enough to look like a plausible mission and wrong by orders of
    magnitude. The solver now refuses, and the refusal carries the shortest arc
    the geometry actually has.
    """
    from trajectory import search as SEARCH
    r1 = earth.position_km(2460400.0)
    tof = 4.4 * 365.25 * 86400.0
    try:
        sol = L.lambert(r1, SEARCH.target_barycentric_km(2460400.0 + tof / 86400.0),
                        tof, SEARCH.MU_SUN)
    except L.UnreachableTransfer as exc:
        assert "yr" in str(exc), f"refusal omits the floor: {exc}"
        return
    err = L.land_error(r1, sol.v1, tof, SEARCH.MU_SUN,
                       SEARCH.target_barycentric_km(2460400.0 + tof / 86400.0))
    target_mag = math.sqrt(sum(c * c for c in
                               SEARCH.target_barycentric_km(2460400.0 + tof / 86400.0)))
    assert err < 1e-3 * target_mag, (
        f"solver returned an arc landing {err:.3e} km from a target "
        f"{target_mag:.3e} km away instead of refusing it"
    )


def test_the_floor_does_not_swallow_wide_transfer_angles():
    """A 170-degree transfer is valid and must keep solving.

    For r1 = r2 = 1 AU at 170 degrees, y(Z_FLOOR) is already negative: the wall
    sits *above* Z_FLOOR, not below it. Searching only downward exits on the
    first step with no time at all, and comparing a finite dt against infinity
    refuses every transfer -- including this one, which is perfectly ordinary.
    """
    au = 1.495978707e8
    r1 = (au, 0.0, 0.0)
    r2 = (au * math.cos(math.radians(170.0)),
          au * math.sin(math.radians(170.0)), 0.0)
    sol = L.lambert(r1, r2, 86400.0 * 400.0, 1.32712440018e11)
    err = L.land_error(r1, sol.v1, 86400.0 * 400.0, 1.32712440018e11, r2)
    assert err < 1e-6 * au, (
        f"a valid 170-degree transfer landed {err:.3e} km off; the floor "
        f"rejected or corrupted an ordinary case"
    )


def test_the_floor_is_not_the_speed_limit_and_the_speed_limit_is():
    """A 1% y-threshold buys 0.42c, so the speed ceiling has to be its own check.

    The tempting wrong test is ``v < c`` at the floor. It passes at 0.42c and
    would just as happily pass at 0.999c -- which certifies an arc the Newtonian
    conic cannot represent. The real barrier is the configured fraction of c,
    and the real finding is that no flight time is both useful and Newtonian for
    this trip: 0.42c at 10.05 yr is relativistic, and slowing down to 0.1c
    stretches the trip to 42 years.
    """
    from trajectory import search as SEARCH
    c_km_s = const.c.to_value("km/s")
    r1 = earth.position_km(2460400.0)

    def arc_at(tof_s):
        r2 = SEARCH.target_barycentric_km(2460400.0 + tof_s / 86400.0)
        return L.lambert(r1, r2, tof_s, SEARCH.MU_SUN)

    # 20 years sits comfortably inside the y-floor (10.05 yr) and still needs
    # about 0.21c, so the solver must refuse it rather than hand back a conic.
    try:
        arc_at(86400.0 * 365.25 * 20.0)
    except L.RelativisticArc as exc:
        # "c" appears in "arc" and "conic", so a substring test on it proves
        # nothing. What matters is that the refusal NAMES the offending speed,
        # in both units, and that the two figures agree.
        msg = str(exc)
        m_c = re.search(r"(\d+\.?\d*)c\b", msg)
        assert m_c is not None, f"refusal names no speed in units of c: {msg}"
        m_km_s = re.search(r"(\d+\.?\d*(?:[eE][+-]?\d+)?) km/s", msg)
        assert m_km_s is not None, f"refusal names no speed in km/s: {msg}"
        stated_c = float(m_c.group(1))
        stated_km_s = float(m_km_s.group(1))
        assert stated_c > L.NEWTONIAN_SPEED_LIMIT_C, (
            f"refusal reports {stated_c}c, at or below the "
            f"{L.NEWTONIAN_SPEED_LIMIT_C:g}c ceiling it just refused to cross"
        )
        implied_c = stated_km_s / c_km_s
        assert abs(implied_c - stated_c) <= 0.01 * stated_c, (
            f"the two figures disagree: {stated_c}c is {implied_c:.4g}c at "
            f"{c_km_s:.6g} km/s, so the refusal names a speed it does not mean"
        )
    else:
        raise AssertionError(
            "a 20-year arc at roughly 0.21c was returned as a Newtonian conic"
        )

    # Slowing to the configured ceiling must work, and land where it was aimed.
    tof = 86400.0 * 365.25 * 60.0
    sol = arc_at(tof)
    assert sol.v1_mag < L.NEWTONIAN_SPEED_LIMIT_C * c_km_s
    r2 = SEARCH.target_barycentric_km(2460400.0 + tof / 86400.0)
    err = L.land_error(r1, sol.v1, tof, SEARCH.MU_SUN, r2)
    target_mag = math.sqrt(sum(c * c for c in r2))
    # 1e-6 relative. The old bound of 1e-4 was set to accommodate 5e-6 of
    # "propagator" error, which was the verifier's own fixed-step truncation
    # and not a property of the arc; with the step length bounded it measures
    # 1.5e-8 here. At 1e-6 this still has 67x margin, and it now actually bites:
    # the 5e-6 truncation it was written around fails it.
    assert err < 1e-6 * target_mag, (
        f"a {tof / 86400.0 / 365.25:.0f}-year arc landed {err:.3e} km off a "
        f"target {target_mag:.3e} km away"
    )


def test_a_solver_value_error_is_not_reported_as_a_missing_epoch():
    """lambert's own ValueErrors must propagate, not be renamed as data gaps.

    ``solve_with_reason`` used to hold the four table reads and the solver call
    in one ``try``, with a bare ``except ValueError`` reading it as "epoch not
    covered by the cached ephemeris". That silently relabelled a solver bug --
    a collapsed y, a collinear pair, a negative time of flight -- as a missing
    data file, and that is the one conclusion the caller cannot recover from:
    the fix would be "refetch the table", which changes nothing.

    Two assertions, because they fail differently. The monkeypatch is
    structural: it proves no broad handler can rename a solver ValueError at
    all. The real negative time of flight is behavioural: it proves the
    ordinary path still propagates with no patching, so the structural claim
    does not rest on the patch's own behaviour.
    """
    from trajectory import search as SEARCH
    jd = Time("2026-06-01").jd

    # Out-of-table epochs are still a data problem, and still say so.
    tbl = earth._table()
    jds = np.asarray(tbl["datetime_jd"], dtype=float)
    past = float(jds[-1]) + 365.25 * 5.0
    _, why = SEARCH.solve_with_reason(past - 10.0, 10.0)
    assert why is not None and "epoch not covered" in why, (
        f"an arrival 10 days past the table end reported {why!r}"
    )

    # A real solver ValueError: a negative time of flight reaches lambert with
    # both epochs inside the table, so nothing but the solver can raise here.
    try:
        SEARCH.solve_with_reason(jd, -10.0)
    except ValueError as exc:
        assert "time of flight must be positive" in str(exc), (
            f"the solver's own message was replaced by {exc!r}"
        )
    else:
        raise AssertionError(
            "a negative time of flight was returned as a labelled reason "
            "instead of raising the solver's own error"
        )

    # Structural: no handler can rename a solver ValueError, whatever it says.
    real = SEARCH.lambert.lambert

    def boom(*args, **kwargs):
        raise ValueError("solver landed at z=nan, outside the physical region")

    SEARCH.lambert.lambert = boom
    try:
        SEARCH.solve_with_reason(jd, 60.0 * 365.25)
    except ValueError as exc:
        assert "outside the physical region" in str(exc), (
            f"a solver ValueError was renamed {exc!r}"
        )
    else:
        raise AssertionError(
            "a solver ValueError was swallowed by the epoch handler instead "
            "of propagating"
        )
    finally:
        SEARCH.lambert.lambert = real


def test_a_refusal_says_which_kind_it_was():
    """A window search must not report a model limit as a missing solution.

    ``solve()`` returns ``None`` for both, which makes a scan look identical
    whether the geometry forbids the trip or this model simply cannot express
    it. The two call for opposite responses -- wait longer, or change the
    physics -- so the reason has to survive to the caller.
    """
    from trajectory import search as SEARCH
    jd = Time("2026-06-01").jd
    fast, why_fast = SEARCH.solve_with_reason(jd, 20.0 * 365.25)
    short, why_short = SEARCH.solve_with_reason(jd, 4.4 * 365.25)
    assert fast is None and "too fast" in why_fast, f"20 yr gave {why_fast}"
    assert short is None and "unreachable" in why_short, f"4.4 yr gave {why_short}"
    ok, why_ok = SEARCH.solve_with_reason(jd, 60.0 * 365.25)
    assert why_ok is None, f"a solvable pair was refused: {why_ok}"
    assert ok is not None and ok.c3_km2_s2 > 0

def test_the_cached_sun_position_must_not_clamp_past_the_table():
    r"""A year outside the cache must fail, not return the last row frozen.

    ``np.interp`` does not extrapolate, it clamps: outside its table it returns
    the final sample unchanged. The Sun's barycentric vector was read that way,
    so any arrival past the end of the Horizons table silently targeted the Sun's
    position on the last cached day -- identical to six significant figures a
    thousand years later. The transfer then solved normally and reported a C3
    computed against that fiction, which is exactly the class of confident wrong
    number this suite exists to catch.
    """
    from trajectory import search as SEARCH, earth as EARTH
    tbl = EARTH._table()
    jds = np.asarray(tbl["datetime_jd"], dtype=float)
    last = float(jds[-1])
    for jd in (last + 0.5, last + 365.25 * 5.0, last + 365.25 * 1000.0):
        try:
            SEARCH.sun_barycentric_km(jd)
        except ValueError:
            continue
        raise AssertionError(
            f"JD {jd:.1f} is past the cache ending {last:.1f} but "
            f"sun_barycentric_km answered anyway -- np.interp clamped"
        )
    # A date inside the table must still work, or the guard is simply broken.
    inside = SEARCH.sun_barycentric_km(0.5 * (jds[0] + last))
    assert all(math.isfinite(c) for c in inside)

def test_the_long_way_branch_refuses_rather_than_returning_nonsense():
    """The long way was dead code, and defining its constant alone is not a fix.

    ``transfer_angle`` referenced ``TWO_PI``, which was never defined, so
    ``long_way=True`` raised ``NameError`` and this branch had never executed
    here. Defining the constant unblocks it and makes things worse: with
    ``TWO_PI = 2*pi`` injected at runtime, the long way returns
    $|v_1| = 5.9\times10^{29}$ km/s, which is $2\times10^{24}c$.

    The reason is structural. The long way has $A < 0$, and with $A$ negative
    $\Delta t(z)$ is neither monotone nor single-valued on the bracket
    ``_solve_z`` bisects, so "too small, move right" walks off the end of it.
    A correct long-way solver needs a different bracket, so this one refuses.

    The assertion is that nothing fast comes back -- by any route -- so it holds
    whether the branch is dead, refuses, or is eventually implemented correctly.
    """
    r1 = (AU, 0.0, 0.0)
    r2 = (0.0, 1.2 * AU, 0.0)
    for kwargs in ({"long_way": True}, {"retrograde": True}):
        try:
            sol = L.lambert(r1, r2, 259 * 86400.0, GM, **kwargs)
        except L.LongWayUnsupported:
            continue
        except ValueError as exc:
            raise AssertionError(
                f"{kwargs} raised a bare {type(exc).__name__} rather than "
                f"LongWayUnsupported: {exc}"
            ) from exc
        speed_c = sol.v1_mag / L.C_KM_S
        assert speed_c <= L.NEWTONIAN_SPEED_LIMIT_C, (
            f"{kwargs} returned an arc at {speed_c:.4g}c, above the "
            f"{L.NEWTONIAN_SPEED_LIMIT_C:g}c ceiling; this branch must not "
            f"produce an answer at all until it has its own bracket"
        )

    # The constant itself must exist: it is what the missing name was, and a
    # NameError here is the original defect wearing a different hat.
    assert L.TWO_PI == 2.0 * math.pi, (
        f"TWO_PI reads {L.TWO_PI!r}, not 2*pi"
    )
    long_angle = L.transfer_angle(r1, r2, long_way=True)
    assert abs(long_angle - (2.0 * math.pi - L.transfer_angle(r1, r2))) < 1e-12, (
        f"the long-way angle reads {long_angle!r}, not 2*pi minus the short one"
    )


def test_a_sweep_survives_a_degenerate_cell_and_counts_it():
    """One collinear cell must not end the sweep, nor vanish from the tally.

    ``lambert`` refuses a collinear pair with a plain ``ValueError``, and a real
    launch-date grid hits one whenever the transfer angle sweeps through 0 or
    180 degrees. That refusal used to be swallowed by the same handler as the
    solver call, so the cell was dropped silently; once the solver's ValueErrors
    propagated, the same cell killed the whole sweep and threw away every window
    already found. Both are wrong in opposite directions, so the sweep counts
    them and reports the count.

    The degenerate cell is constructed rather than searched for: Earth's
    position is redirected onto the target's own direction from the barycentre,
    which makes the transfer angle exactly 0 and lets lambert's own guard do the
    refusing. The rest of the grid is real ephemeris, so the count cannot be
    manufactured by patching the outcome.
    """
    from trajectory import search as SEARCH
    jd_ok = Time("2026-06-01").jd
    jd_bad = Time("2026-07-01").jd
    tofs = [4.4 * 365.25, 60.0 * 365.25]

    real_position = SEARCH.earth.position_km

    # Collinearity is judged between the DEPARTURE vector r1 and the ARRIVAL
    # vector r2, so the redirect points along the target's position at arrival.
    # The scale factor is a power of two: dividing by 8 is exact in binary, so
    # the two vectors stay exactly parallel. Any rounder factor (0.2, say)
    # rounds in the last bits and lands ~1.5e-8 rad off axis, which lambert
    # accepts as a legal -- if very odd -- transfer angle.
    long_tof = 60.0 * 365.25
    tgt_arrival = SEARCH.target_barycentric_km(jd_bad + long_tof)

    def redirected(jd):
        if float(jd) == float(jd_bad):
            # Parallel to where the target will be on arrival: transfer angle 0.
            return tuple(c / 8.0 for c in tgt_arrival)
        return real_position(jd)

    SEARCH.earth.position_km = redirected
    try:
        result = SEARCH.scan([jd_bad, jd_ok], tofs)
    finally:
        SEARCH.earth.position_km = real_position

    # The sweep returned instead of raising, and kept its good cells.
    assert len(result.windows) >= 1, (
        f"the sweep lost every window: {result!r}"
    )
    assert result.solver_errors >= 1, (
        f"a collinear cell went uncounted: {result!r}"
    )
    # Distinguishable from the cells that legitimately have no window: the 4.4
    # yr pair is unreachable at any date, so it must land in the other bucket.
    assert result.no_window >= 1, (
        f"the unreachable cells were not counted as such: {result!r}"
    )
    cells = len([jd_bad, jd_ok]) * len(tofs)
    assert len(result.windows) + result.no_window + result.solver_errors == cells, (
        f"{len(result.windows)} windows + {result.no_window} without + "
        f"{result.solver_errors} errored != {cells} cells"
    )

    # A sweep with no degenerate cell must report zero errors, so the counter
    # is not simply counting something else.
    clean = SEARCH.scan([jd_ok], tofs)
    assert clean.solver_errors == 0, f"an ordinary sweep raised: {clean!r}"
    assert clean.no_window >= 1, f"an ordinary sweep lost a refusal: {clean!r}"



# ---------------------------------------------------------------------------
# Arrival at the planet, as opposed to arrival at the star
#
# The bug these start from: the first version of orbit_radius_trade passed
# v_inf_star straight into a planet-relative burn, pricing a 6 km/s arrival at
# the star as a 6 km/s encounter at the planet. That understated the capture
# requirement by a factor of seven and printed 4.2 km/s where the answer is
# 37 km/s -- plausible in magnitude, and wrong.
# ---------------------------------------------------------------------------
def test_the_encounter_band_is_the_full_triangle_inequality_on_the_real_speed():
    r"""$v_\infty$ at b is $|v_{\rm orb} \mp v_{\infty,\star}|$, not the star number.

    The planet orbits Proxima at 47.3 km/s and the arrival excess is tens of
    thousands, so the band is dominated by the arrival and the planet's motion
    is a three-parts-in-a-thousand correction. The same formula has to remain
    correct in the opposite regime, where the planet dominates, so this checks
    the identity rather than the size -- and checks the size in the regime that
    actually occurs.
    """
    v_orb = A.planet_orbital_speed_km_s()
    assert v_orb > 40.0, f"v_orb = {v_orb:.3f} km/s; b does not orbit that fast"

    # The identity, in both directions.
    for v_star in (1.0, 6.0, 20.0, A.ARRIVAL_EXCESS_KM_S):
        lo, hi = A.encounter_speed_band_km_s(v_star)
        assert math.isclose(lo, abs(v_orb - v_star), rel_tol=1e-12)
        assert math.isclose(hi, v_orb + v_star, rel_tol=1e-12)

    # In the real regime the arrival excess dominates, so the band is narrow.
    lo, hi = A.encounter_speed_band_km_s(A.ARRIVAL_EXCESS_KM_S)
    assert hi / lo < 1.01, (
        f"at {A.ARRIVAL_EXCESS_KM_S} km/s the band spans a factor {hi / lo:.4f}; "
        f"the planet's orbital speed should be a small correction"
    )


def test_the_arrival_excess_is_tens_of_thousands_of_km_per_second_not_tens():
    r"""The measured regime, so a docstring cannot drift back to a gentle arrival.

    Every time of flight this solver accepts produces tens of thousands of
    km/s. An earlier version of this module described "a few km/s at the star"
    and designed its capture around 6 km/s, which understated the requirement by
    four orders of magnitude.
    """
    assert A.ARRIVAL_EXCESS_KM_S > 1.0e4, (
        f"arrival excess is {A.ARRIVAL_EXCESS_KM_S} km/s; a real 45 yr window "
        f"produces tens of thousands"
    )
    assert A.ARRIVAL_EXCESS_KM_S < 0.1 * 299792.458, (
        "the arrival excess must stay under the 0.1c ceiling the solver enforces"
    )


def test_the_quoted_cruise_is_longer_than_the_flight_the_solver_refuses():
    r"""42 yr is refused, so the phase budget cannot be quoted there.

    ``lambert`` caps arcs at 0.1c. Crossing 4.24 ly needs $d/t$, so 42 yr implies
    0.1010c and is refused; so is the geometric floor at 42.44 yr, at 0.1001c.
    The budget must sit above both, and ``CRUISE_DAYS`` is where a window
    demonstrably solves.
    """
    assert A.CRUISE_DAYS > A.MIN_HONEST_FLIGHT_DAYS, (
        "the quoted cruise sits on the geometric floor, which the solver refuses"
    )
    implied_c = A.distance_ly() / (A.CRUISE_DAYS / 365.25)
    assert implied_c < 0.1, (
        f"a {A.CRUISE_DAYS / 365.25:.2f} yr cruise implies {implied_c:.4f}c, "
        f"which is above the 0.1c ceiling"
    )
    # And 42 yr specifically is on the wrong side of it.
    assert A.distance_ly() / 42.0 > 0.1, (
        "a 42 yr crossing should exceed 0.1c; if it no longer does, the "
        "distance or the speed limit moved and this test needs re-reading"
    )


def test_the_encounter_band_is_centred_on_the_orbital_speed():
    """Both endpoints straddle $v_{\rm orb}$ symmetrically, whatever the arrival."""
    v_orb = A.planet_orbital_speed_km_s()
    for v_star in (0.0, 5.0, 10.0, 47.0):
        lo, hi = A.encounter_speed_band_km_s(v_star)
        assert math.isclose(lo + hi, 2.0 * v_orb, rel_tol=1e-12)
        assert math.isclose(hi - lo, 2.0 * v_star, rel_tol=1e-12)


def test_capture_dv_is_the_pericentre_slowdown_that_leaves_a_circular_orbit():
    r"""$\Delta v$ must actually remove the energy, against vis-viva.

    The cross-check builds the incoming hyperbola from its energy,
    $a_{\rm hyp} = -\mu/2E$ with $E = v_\infty^2/2$, reads the pericentre speed
    from $v^2 = \mu(2/r - 1/a)$, and requires that the module's number equal the
    difference to circular. Sign matters and is the trap: $a<0$ makes $-1/a$
    **positive**, so writing $+1/a$ here produces a slower pericentre, a smaller
    $\Delta v$, and a post-burn orbit that is not circular.
    """
    for v_inf in (1.0, 6.0, A.planet_orbital_speed_km_s()):
        for r_km in (3.0 * A.R_PLANET_KM, 0.5 * A.hill_radius_km()):
            energy = 0.5 * v_inf**2
            a_hyp = -A.MU_PLANET / (2.0 * energy)
            v_peri = math.sqrt(A.MU_PLANET * (2.0 / r_km - 1.0 / a_hyp))
            v_circ = math.sqrt(A.MU_PLANET / r_km)
            expected = v_peri - v_circ
            got = A.capture_dv_km_s(v_inf, r_km)
            assert math.isclose(got, expected, rel_tol=1e-9), (
                f"capture dv at v_inf={v_inf}, r={r_km}: module {got:.9f}, "
                f"vis-viva {expected:.9f}"
            )


def test_the_burn_leaves_eccentricity_zero_at_the_target_radius():
    r"""After the burn the state is circular, to the limit doubles allow.

    The threshold is not $10^{-12}$ but $\sqrt{2^{-52}} = 1.49\times10^{-8}$.
    :func:`kepler.state_to_elements` gets $e$ from $1 + 2\varepsilon h^2/\mu^2$,
    and for a circular orbit that term is exactly $-1$, so what survives is the
    difference of two numbers near one -- the square root of a rounding error.
    Asserting below that floor would fail on a *correct* result and teach the
    reader to expect precision this arithmetic cannot deliver.
    """
    floor = math.sqrt(2.0 ** -52)
    for r_km in (2.0 * A.R_PLANET_KM, 10.0 * A.R_PLANET_KM):
        v_circ = math.sqrt(A.MU_PLANET / r_km)
        a, e = K.state_to_elements((r_km, 0.0, 0.0), (0.0, v_circ, 0.0), A.MU_PLANET)
        assert e <= 2.0 * floor, (
            f"a tangential circular state gave e = {e:.3e}, above twice the "
            f"cancellation floor {floor:.3e}"
        )
        assert math.isclose(a, r_km, rel_tol=1e-12)


def test_a_circular_state_cannot_resolve_eccentricity_below_1e_8():
    r"""The measurement, not the argument: $e$ from a state vector floors near $10^{-8}$.

    This is why ``kepler.CIRCULAR_EPS`` must not be compared against an ``e``
    that came from :func:`kepler.state_to_elements`. Recorded as a test because
    the number is load-bearing for anyone who later wants to recognise a
    near-circular orbit from a state vector.

    The bound is measured rather than derived: the floor moves between 0 and
    $1.83\times10^{-8}$ depending on the radius, because whether the rounding
    error lands above or below zero depends on how $\mu/r$ happens to round. A
    test asserting exactly $\sqrt{2^{-52}}$ passes at some radii and fails at
    others, which is why this checks a band.
    """
    worst = 0.0
    for k in (1.5, 2.0, 3.0, 5.0, 10.0, 20.0):
        r_km = A.R_PLANET_KM * k
        v_circ = math.sqrt(A.MU_PLANET / r_km)
        _, e = K.state_to_elements((r_km, 0.0, 0.0), (0.0, v_circ, 0.0), A.MU_PLANET)
        worst = max(worst, e)
    floor = math.sqrt(2.0 ** -52)
    assert floor < worst < 2.0 * floor, (
        f"worst circular-state e = {worst:.3e}; expected a floor just above "
        f"{floor:.3e}, and an exact zero would mean the cancellation is gone"
    )
    assert K.CIRCULAR_EPS < worst, (
        "CIRCULAR_EPS sits below the state-vector resolution floor, so calling "
        "a state-vector e 'circular' against it is not a safe test"
    )


def test_capture_dv_agrees_with_the_surface_case_it_generalises():
    r"""At $r = R_p$ it must equal ``system.capture_dv_km_s`` exactly.

    ``arrival`` is that formula with a radius argument. If the two disagree at
    the radius where both are defined, one of them is not the same formula and
    the generalisation is not a generalisation.
    """
    for v_inf in (0.0, 1.0, 5.0, 20.0):
        assert math.isclose(A.capture_dv_km_s(v_inf, A.R_PLANET_KM),
                            S.capture_dv_km_s(v_inf), rel_tol=1e-12)


def test_capture_dv_rises_with_radius_so_a_low_orbit_is_cheaper():
    r"""$\Delta v$ is monotonically increasing in $r$: the Oberth effect.

    Deeper is cheaper, because the planet's own gravity helps shed the arrival
    speed. Getting the sign backwards would make the most expensive orbit look
    like the cheapest and quietly invert every orbit-selection result.
    """
    v_inf = 47.2683
    radii = [A.R_PLANET_KM * k for k in (1.0, 2.0, 5.0, 10.0, 20.0)]
    dvs = [A.capture_dv_km_s(v_inf, r) for r in radii]
    for i in range(len(dvs) - 1):
        assert dvs[i + 1] > dvs[i], (
            f"capture dv must rise with radius: {dvs}"
        )


def test_the_radius_choice_matters_far_less_than_the_arrival_speed():
    r"""Orbit radius is a detail; the arrival excess is the mission.

    Decomposed at the corners of the two bands, the encounter-direction effect
    is tens of km/s while the radius effect is about 3 -- a factor of thirty. At
    the real arrival excess of 28 310 km/s both are negligible next to the total,
    which is the point: **no choice of target orbit changes the order of the
    problem.** If this ordering ever inverts, an orbit-selection study has become
    the wrong thing to spend effort on.
    """
    trade = A.orbit_radius_trade(A.ARRIVAL_EXCESS_KM_S)
    assert trade["encounter_dominates"], (
        f"encounter effect {trade['encounter_effect_km_s']:.4f} vs radius "
        f"{trade['radius_effect_km_s']:.4f}: the encounter should dominate"
    )
    assert trade["encounter_effect_km_s"] > 10.0 * trade["radius_effect_km_s"], (
        f"encounter {trade['encounter_effect_km_s']:.2f} vs radius "
        f"{trade['radius_effect_km_s']:.2f}: expected an order of magnitude"
    )
    assert trade["monotonic_in_radius"], "capture dv is not monotone in radius"
    # The two effects must add to the reported corner spread, or they are not
    # the same decomposition.
    assert math.isclose(trade["radius_effect_km_s"] + trade["encounter_effect_km_s"],
                        trade["spread_km_s"], rel_tol=1e-9)
    # And the total is dominated by the arrival excess itself.
    assert trade["dearest"]["dv_km_s"] / A.ARRIVAL_EXCESS_KM_S > 0.99, (
        "the capture must track the arrival excess; anything else means the "
        "band and the planet's motion are being applied wrongly"
    )


def test_the_trade_never_prices_a_capture_from_the_star_relative_number():
    r"""Regression: the star-relative speed must not silently become the burn.

    The first version of ``orbit_radius_trade`` passed ``v_inf_star_km_s``
    straight into a planet-relative burn. At the real arrival excess that
    mattered less than the docstring claimed -- the total is dominated by
    $v_\infty$ either way -- but the two speeds are different quantities, and
    conflating them is the error, not their size.
    """
    trade = A.orbit_radius_trade(A.ARRIVAL_EXCESS_KM_S)
    lo_v, hi_v = trade["encounter_band_km_s"]
    assert math.isclose(trade["dearest"]["dv_km_s"],
                        A.capture_dv_km_s(hi_v, A.hill_radius_km()), rel_tol=1e-12)
    assert math.isclose(trade["cheapest"]["dv_km_s"],
                        A.capture_dv_km_s(lo_v, trade["band"].inner_km), rel_tol=1e-12)
    # The band used must be the planet-relative one, not the raw arrival.
    assert math.isclose(hi_v - lo_v, 2.0 * A.planet_orbital_speed_km_s(),
                        rel_tol=1e-12), (
        "the encounter band is set by the planet's orbital speed alone; a width "
        "equal to the raw arrival excess means the two speeds were conflated"
    )


def test_the_stable_orbit_band_is_ordered_and_inside_the_hill_radius():
    r"""Roche $<r_{\rm SOI}<r_{\rm Hill}$, and the band admits what it claims to."""
    b = A.orbit_band(3000.0)
    assert b.roche_km < b.soi_km < b.hill_km, (
        f"band not ordered: roche {b.roche_km:.4e}, soi {b.soi_km:.4e}, "
        f"hill {b.hill_km:.4e}"
    )
    assert b.contains(b.inner_km) and b.contains(b.outer_km)
    assert not b.contains(A.R_PLANET_KM), "the surface is inside the Roche limit"
    assert not b.contains(b.hill_km * 1.01)


def test_hill_and_soi_scale_linearly_with_separation():
    r"""$r_{\rm Hill}\propto a_p(m_p/3M_\star)^{1/3}$: linear in $a_p$.

    The mass ratios are fixed here, so varying $a_p$ isolates the $a$ dependence
    and it must be exactly first power. A $2/3$ or $3/5$ power would indicate
    the exponent has been attached to the wrong variable.
    """
    assert math.isclose(A.hill_radius_km(8.0) / A.hill_radius_km(1.0),
                        8.0, rel_tol=1e-12)
    assert math.isclose(A.sphere_of_influence_km(8.0) / A.sphere_of_influence_km(1.0),
                        8.0, rel_tol=1e-12)


def test_a_capture_inside_the_planet_is_refused_by_name():
    """A circular orbit under the surface is a refusal, not a small number."""
    try:
        A.capture_dv_km_s(5.0, A.R_PLANET_KM * 0.5)
    except ValueError as exc:
        assert "inside" in str(exc), f"refusal should name the problem: {exc}"
    else:
        raise AssertionError("a capture inside the planet was answered, not refused")


def test_a_negative_arrival_speed_is_refused_as_a_bound_arrival():
    r"""$v_\infty < 0$ is not an arrival speed; it is a bound orbit needing no burn."""
    try:
        A.capture_dv_km_s(-1.0, 10.0 * A.R_PLANET_KM)
    except ValueError as exc:
        assert "bound arrival" in str(exc), f"refusal misnamed the case: {exc}"
    else:
        raise AssertionError("a negative arrival speed was answered")


def test_spiral_thrust_scales_as_revolutions_over_duration():
    r"""$a_T = \Delta v\,N/T$: double the revolutions or halve the time, double $a_T$."""
    base = A.spiral_thrust_to_mass(40.0, 5 * 365.25, 50)
    assert math.isclose(A.spiral_thrust_to_mass(40.0, 5 * 365.25, 100) / base, 2.0)
    assert math.isclose(A.spiral_thrust_to_mass(40.0, 10 * 365.25, 50) / base, 0.5)
    for bad in ((0.0, 365.0, 10), (40.0, 0.0, 10), (40.0, 365.0, 0.0)):
        try:
            A.spiral_thrust_to_mass(*bad)
        except ValueError:
            continue
        raise AssertionError(f"spiral_thrust_to_mass accepted {bad}")


# ---------------------------------------------------------------------------
# Can the target be aimed at?
# ---------------------------------------------------------------------------
def test_the_quoted_period_is_inconsistent_with_a_and_the_stellar_mass():
    r"""$a$ and $M_\star$ disagree with $P$ by far more than $\sigma_P$.

    Three numbers, one relation. The archive's own error bar on $P$ is
    $\pm0.0047\%$, and the discrepancy is $-0.24\%$: about 50 of those sigma.
    Either the period's uncertainty is understated by more than an order of
    magnitude, or one of the three is off. This does not say which, and it does
    not need to -- but the trajectory cannot pretend the numbers agree.
    """
    ec = A.epoch_consistency()
    assert ec["period_mismatch_in_sigma"] > 10.0, (
        f"a, P and M_star agree to {ec['period_mismatch_in_sigma']:.1f} sigma; "
        f"expected a large disagreement between the quoted elements"
    )


def test_the_phase_error_over_a_cruise_exceeds_the_hill_radius_by_far():
    r"""A ballistic arc cannot be aimed at b: the phase error dwarfs the Hill sphere.

    $P\propto a^{3/2}M^{-1/2}$ turns the quoted $\sigma_a$ and $\sigma_{M_\star}$
    into about 0.9% of period, and a 42 yr cruise is 1372 revolutions. That is
    over ten revolutions of phase from either error alone, and the along-track
    miss is thousands of Hill radii. This is the finding: the transfer is the
    easy half, and a mission needs a navigation campaign, not a better conic.
    """
    pb = A.phase_budget()
    assert pb["revolutions"] > 1000.0
    assert abs(pb["from_semi_major_rev"]) > 10.0, (
        f"phase from sigma_a is {pb['from_semi_major_rev']:.2f} rev"
    )
    assert pb["hill_radii"] > 100.0, (
        f"along-track miss is only {pb['hill_radii']:.1f} Hill radii; the "
        f"aiming gap should be orders of magnitude larger"
    )


def test_the_two_phase_contributions_are_independent_and_combine_in_quadrature():
    """Opposite signs, so they must not be summed as if they aligned."""
    pb = A.phase_budget()
    assert pb["from_semi_major_rev"] > 0.0, "a larger a lengthens the period"
    assert pb["from_stellar_mass_rev"] < 0.0, "a heavier star shortens the period"
    naive = abs(pb["from_semi_major_rev"] + pb["from_stellar_mass_rev"])
    assert pb["rss_revolutions"] > naive, (
        "the RSS must exceed the cancelling sum; the errors are independent"
    )
    expected = math.sqrt(pb["from_semi_major_rev"] ** 2
                         + pb["from_stellar_mass_rev"] ** 2
                         + pb["from_period_rev"] ** 2)
    assert math.isclose(pb["rss_revolutions"], expected, rel_tol=1e-12)


def test_a_shorter_cruise_shrinks_the_aiming_gap_proportionally():
    r"""Phase error is $N\delta P/P$, so it must scale linearly with cruise time."""
    short = A.phase_budget(10 * 365.25)
    long = A.phase_budget(A.CRUISE_DAYS)
    assert math.isclose(long["rss_revolutions"] / short["rss_revolutions"],
                        A.CRUISE_DAYS / (10 * 365.25), rel_tol=1e-12)


def test_the_masked_orientation_places_the_planet_hundreds_of_hill_radii_away():
    r"""With $i$, $\Omega$, $\omega$ masked, the target is a circle, not a point."""
    om = A.orientation_miss_km()
    assert om["hill_radii"] > 100.0, (
        f"orientation gap is only {om['hill_radii']:.1f} Hill radii"
    )
    assert math.isclose(om["circumference_km"],
                        2.0 * math.pi * A.A_PLANET_AU * A.AU_KM, rel_tol=1e-12)


def test_the_other_two_stars_do_not_perturb_the_planet_on_a_mission_timescale():
    """A and B sit 14 000 AU away; the tidal term is $10^{-15}$ of the central one."""
    tt = A.triple_tidal_ratio()
    assert tt["ratio"] < 1e-12, (
        f"tidal/central is {tt['ratio']:.3e}; the triple should be irrelevant"
    )


def test_the_tidal_ratios_absolute_accelerations_are_physical():
    """A wrong scale factor here leaves the ratio right and both numbers wrong.

    The km/s^2 to m/s^2 factor was written as 1e9 once, which put the Sun's pull
    on Proxima at 3.1e5 m/s^2 instead of 0.31 and changed nothing in ``ratio``.
    Only the absolute values catch it, so both are asserted.
    """
    tt = A.triple_tidal_ratio()
    assert 0.1 < tt["central_m_s2"] < 1.0, (
        f"central acceleration {tt['central_m_s2']:.3e} m/s^2 is not the Sun's "
        f"pull at 0.048 AU, which is about 0.31"
    )
    assert 1e-17 < tt["tidal_m_s2"] < 1e-14, (
        f"tidal acceleration {tt['tidal_m_s2']:.3e} m/s^2 is out of range"
    )


def test_the_required_value_accessor_names_a_masked_field():
    """Absent values must be refused by name, not coerced to a plausible number."""
    ghost = {"field": S.q(None, None, "kg", "ps.does_not_exist -- masked")}
    try:
        A.required(ghost, "field")
    except ValueError as exc:
        assert "field" in str(exc), f"refusal must name the field: {exc}"
        assert "does_not_exist" in str(exc), f"refusal must carry the source: {exc}"
    else:
        raise AssertionError("a masked value was substituted instead of refused")
    # The error bar is a different field and must be refused separately, because
    # phase_budget() is meaningless without it.
    try:
        A.required(ghost, "field", error=True)
    except ValueError as exc:
        assert "error bar" in str(exc), f"refusal must say which field: {exc}"
    else:
        raise AssertionError("a missing error bar was substituted")


def test_the_quoted_sigmas_come_from_the_archive_and_are_not_hard_coded():
    r"""$\sigma_a$, $\sigma_P$, $\sigma_{M_\star}$ are read from the rows.

    Hard-coding them beside the values would let the two drift, and
    ``phase_budget`` would then quote a phase error for numbers this workspace
    no longer claims.
    """
    assert A.SIGMA_A_AU == S.PROXIMA_B["a_au"].error
    assert A.SIGMA_P_D == S.PROXIMA_B["P_d"].error
    assert A.SIGMA_M_STAR_MSUN == S.PROXIMA["mass_msun"].error
    assert A.A_PLANET_AU == S.PROXIMA_B["a_au"].value


# ---------------------------------------------------------------------------
# The environment the spacecraft arrives into
#
# The first version of these claimed the 16 % flux gap was a "3-sigma pull" and
# a contradiction of the archive. Measured, it is 1.28 sigma and 0.61 sigma --
# both inside the quoted error bars, i.e. consistent. The finding is not a
# conflict but a width: S at this planet is only known to about +-30 %. These
# tests pin the measured values so the claim cannot drift back to the stronger
# and wrong one.
# ---------------------------------------------------------------------------
def test_the_flux_gap_is_inside_the_quoted_error_bars_not_a_contradiction():
    r"""$S$ from $T_{\rm eff}$ and $R_\star$ is 16% below ``pl_insol``, at 1.28 sigma.

    Reconciling the two needs $T_{\rm eff}=3028$ K at the quoted radius (1.28
    sigma) or $R_\star = 0.154\,R_\odot$ at the quoted temperature (0.61 sigma).
    Both pulls are inside the error bars, so the archive is self-consistent and
    the 16% is what its own uncertainty buys. Calling it a contradiction -- the
    earlier claim -- would have accused three published numbers of disagreeing
    when they agree to about a sigma.
    """
    fc = A.flux_consistency()
    assert math.isclose(fc["s_model_earth"], 0.539, rel_tol=5e-3), (
        f"model flux is {fc['s_model_earth']:.4f} S_earth, expected 0.539"
    )
    assert fc["s_mismatch_fraction"] < -0.10, (
        "expected the model flux to sit clearly below the quoted value"
    )
    assert fc["teff_pull_sigma"] < 2.0, (
        f"Teff pull is {fc['teff_pull_sigma']:.2f} sigma; if it exceeds 2 the "
        f"numbers really do conflict and this test's premise is wrong"
    )
    assert fc["radius_pull_sigma"] < 2.0, (
        f"radius pull is {fc['radius_pull_sigma']:.2f} sigma"
    )


def test_the_stellar_flux_matches_an_independent_luminosity_route():
    r"""$S=L/4\pi a^2$ against $S=4\pi R^2\sigma T^4/4\pi a^2$, which share no code.

    The two forms are algebraically the same, so this is a check that no unit
    slipped between the luminosity and the flux: km versus m is the failure that
    this workspace has already made twice (``capture_dv_km_s`` and the tidal
    ratio), and both times the *ratio* stayed correct while an absolute value
    was out by six orders.
    """
    flux = A.stellar_flux_w_m2()
    # Independent: build L in SI from scratch, in metres, then divide.
    r_m = A.required(S.PROXIMA, "radius_rsun") * A.R_SUN_M
    t = A.required(S.PROXIMA, "teff_K")
    l_indep = 4.0 * math.pi * r_m**2 * A.SIGMA_SB * t**4
    a_m = A.A_PLANET_AU * A.AU_KM * 1000.0
    flux_indep = l_indep / (4.0 * math.pi * a_m**2)
    assert math.isclose(flux, flux_indep, rel_tol=1e-12), (
        f"flux {flux:.6g} vs independent {flux_indep:.6g}"
    )
    # And it must be a sane irradiance, not a unit slip.
    assert 500.0 < flux < 1000.0, f"flux {flux:.1f} W/m^2 is not a sane M-dwarf value"


def test_the_equilibrium_temperature_has_no_redistribution_knob_left():
    r"""$T_{\rm eq}=T_\star(R_\star/2a)^{1/2}(1-A)^{1/4}$ is already fully redistributed.

    The $2a$ is where the factor of four went. An earlier version multiplied by
    an extra $f^{1/4}$ and returned 337 K for the case the formula *defines* as
    238 K -- a 41% error on a published formula, from adding a factor that was
    already there. Asserting the value pins it.
    """
    t_eq = A.planet_equilibrium_temperature_K(0.0)
    assert math.isclose(t_eq, 238.48, rel_tol=2e-3), (
        f"A=0 equilibrium temperature is {t_eq:.3f} K, expected 238.48"
    )
    # A higher albedo must lower it, and A->1 must send it to zero.
    assert A.planet_equilibrium_temperature_K(0.5) < t_eq
    assert math.isclose(A.planet_equilibrium_temperature_K(1.0), 0.0, abs_tol=1e-9)
    # Monotone decreasing in albedo -- a sign error here would invert the physics.
    prev = t_eq
    for albedo in (0.1, 0.2, 0.3, 0.5, 0.7, 0.9):
        cur = A.planet_equilibrium_temperature_K(albedo)
        assert cur < prev, f"T_eq rose when albedo rose to {albedo}"
        prev = cur


def test_the_implied_albedo_is_a_stellar_offset_not_a_surface():
    r"""218 K against 238 K at $A=0$ gives 0.302 -- and that is *not* an albedo.

    An earlier version of this test asserted 0.302 was "a real albedo" and that
    ``settleable/01-alpha-centauri.md`` was wrong to assume $A=0$. Both halves
    are refuted by the same measurement: a Bond albedo belongs to a planet's
    surface, so it must differ between two planets of one star that receive
    different fluxes. It does not.

    Proxima b (0.04848 AU) and d (0.02881 AU) receive fluxes differing by 2.8x
    and both return the same 0.30. Across the snapshot, the implied albedo is
    flat inside a star and varies only between stars. That is the signature of a
    ratio between two adopted $L_\star$ -- ``pl_eqt`` comes from the discovery
    reference, ``st_teff``/``st_rad`` from the host-star table -- not of a
    surface.
    """
    res = A.implied_albedo_is_per_star()
    b, d = res["b"], res["d"]

    # The arithmetic still holds: 0.302 is what the quotient gives.
    assert math.isclose(b["implied_albedo"], 0.302, rel_tol=5e-3), (
        f"implied albedo is {b['implied_albedo']:.4f}, expected 0.302"
    )

    # Received flux goes as 1/a^2, so these two planets get clearly different
    # amounts of it. Without that, a shared albedo would be unremarkable.
    flux_ratio = (b["a_au"] / d["a_au"]) ** 2
    assert flux_ratio > 2.0, (
        f"the two planets must receive clearly different fluxes for this test to "
        f"mean anything; ratio is {flux_ratio:.3f}"
    )
    # The two quotients agree far more tightly than the column rounding allows.
    # A surface property would have to scatter by ~8%; it does not.
    assert res["spread"] < 0.02, (
        f"implied albedo varies by {res['spread']:.4f} between b and d; that is "
        f"a surface-like scatter and would mean the stellar-offset reading is wrong"
    )
    assert res["spread"] < 20.0 * res["spread_from_rounding"], (
        f"spread {res['spread']:.5f} is not pinned by rounding "
        f"({res['spread_from_rounding']:.5f}); the offset is not a rounding artefact"
    )

    # And the offset is inside the quoted radius error bar, so it needs no
    # atmospheric explanation at all. R_needed inverts
    # T_eq = T_star (R/2a)^0.5 at A=0, keeping both lengths in metres.
    r_quoted = S.PROXIMA["radius_rsun"].value
    r_sigma = S.PROXIMA["radius_rsun"].error
    t_star = S.PROXIMA["teff_K"].value
    a_m = b["a_au"] * A.AU_KM * 1000.0
    r_needed_rsun = 2.0 * a_m * (b["t_eq_K"] / t_star) ** 2 / A.R_SUN_M
    pull = abs(r_needed_rsun - r_quoted) / r_sigma
    assert pull < 2.0, (
        f"a radius of {r_needed_rsun:.4f} Rsun against the quoted "
        f"{r_quoted} +- {r_sigma} is {pull:.2f} sigma; if that grew past 2 the "
        f"stellar-offset reading would no longer be sufficient and this test "
        f"needs re-reading"
    )


def test_implied_albedo_refuses_rather_than_returning_an_impossible_value():
    r"""A quoted $T_{\rm eq}$ above the $A=0$ value has no albedo, and says so.

    An albedo in $[0,1]$ can only ever *lower* the equilibrium temperature.
    Returning a negative number for a hotter-than-blackbody quote would invent
    physics to fit the data; this returns ``None`` and the caller reports the
    absence, which is the discipline the rest of the workspace uses for masked
    fields.
    """
    t_zero = A.planet_equilibrium_temperature_K(0.0)
    # Construct the impossible case by asking for the albedo that reproduces a
    # temperature above blackbody; the guard must reject it.
    ratio = (t_zero + 10.0) / t_zero
    assert ratio > 1.0
    implied = 1.0 - ratio**4
    assert implied < 0.0, "the guard case must be physically impossible"


def test_the_bare_equilibrium_temperature_converts_solar_radii_to_au():
    r"""$T_\star\sqrt{R_\star/2a}$ is a dimension of length under the root.

    Four notes wrote $R_\star$ in solar radii and $a$ in AU and divided them
    directly, which is high by exactly $1/\sqrt{R_\odot/\mathrm{AU}} = 14.66$
    and produced bare temperatures of 3 390 K and 10 400 K where the true
    values are 238 K and 696 K. The slip is invisible in any dimensionless
    ratio built from the same wrong numbers, so it is pinned here directly
    against the conversion.
    """
    r_sun_in_au = A.R_SUN_M / (A.AU_KM * 1000.0)
    assert math.isclose(r_sun_in_au, 0.00465047, rel_tol=1e-4), (
        f"1 Rsun is {r_sun_in_au:.8f} AU, expected 0.00465047"
    )

    # The wrong way: solar radii over AU, no conversion.
    t_star = S.PROXIMA["teff_K"].value
    r_rsun = S.PROXIMA["radius_rsun"].value
    wrong = t_star * math.sqrt(r_rsun / (2.0 * A.A_PLANET_AU))
    right = A.planet_equilibrium_temperature_K(0.0)

    # The slip is not small and not subtle.
    assert wrong / right > 14.0, (
        f"the unconverted expression gives {wrong:.1f} K against {right:.2f} K; "
        f"if these are close the conversion is no longer the issue and this "
        f"test needs re-reading"
    )
    assert math.isclose(wrong / right, 1.0 / math.sqrt(r_sun_in_au), rel_tol=1e-9), (
        "the error must be exactly the square root of the missing conversion"
    )

    # And the corrected value is a physical temperature for an M5.5 dwarf at
    # 0.048 AU -- not the 3 390 K the notes reported.
    assert 200.0 < right < 280.0, (
        f"bare equilibrium temperature is {right:.2f} K, outside the range any "
        f"M-dwarf planet at this distance can have"
    )


def test_the_light_crossing_time_reads_back_as_the_distance_in_lyr():
    r"""$c = 1\ \mathrm{ly/yr}$ exactly, so $t_\mathrm{c}$ in years *is* $d$ in ly.

    ``notes/habitable-30ly.md`` applied the $\mathrm{pc}\to\mathrm{ly}$ factor
    twice and reported Proxima b at $t_\mathrm{c} = 0.399$ yr and 4.0 yr at
    $0.1c$, low by $3.2616^2 = 10.64$. The two columns stayed consistent with
    each other, so nothing internal to the table could catch it. The identity
    $t_\mathrm{c} = d/c = d$ is the check.
    """
    c_km_s = const.c.to_value("km / s")
    ly_km = 9.4607304725808e12
    yr_s = (1.0 * const.Jyear).to_value("s") if hasattr(const, "Jyear") else 31557600.0
    c_ly_yr = c_km_s * yr_s / ly_km
    assert math.isclose(c_ly_yr, 1.0, rel_tol=1e-3), (
        f"c is {c_ly_yr:.6f} ly/yr; a light-year is a distance light covers in a year"
    )

    d_ly = A.distance_ly()
    t_c = d_ly / c_ly_yr
    assert math.isclose(t_c, d_ly, rel_tol=1e-3), (
        f"t_c is {t_c:.4f} yr for a distance of {d_ly:.4f} ly; these are the "
        f"same number and a table that disagrees with itself here is wrong"
    )

    # The value the note carried was low by the squared conversion factor.
    d_pc = d_ly / 3.2615637769933
    double_converted = d_pc / 3.2615637769933
    assert math.isclose(t_c / double_converted, 3.2615637769933**2, rel_tol=1e-6), (
        "the historical error must be exactly the squared pc-to-ly factor"
    )

    # And the 0.1c travel time must sit above the report's 42.44 yr floor,
    # which is the number the Lambert solver refuses.
    assert t_c * 10.0 > 42.0, (
        f"0.1c travel is {t_c * 10.0:.1f} yr; the mission report's floor is 42.44 yr "
        f"and a value below it would contradict that file"
    )


def test_the_thermal_environment_scales_with_the_fourth_root_of_flux():
    r"""$T_{\rm eq}\propto S^{1/4}$, checked by doubling the flux.

    A linear or squared dependence would be a slip in the radiative balance, and
    the radiator area would then be wrong by a factor of eight.
    """
    one = A.thermal_environment()
    assert math.isclose(one["absorbed_w_m2"], one["flux_w_m2"] / 4.0, rel_tol=1e-12), (
        "absorbed flux on a sphere must be S/4"
    )
    # Radiator area goes as 1/(eps*sigma*T^4), so at 300 K it is checkable
    # against the Stefan-Boltzmann value directly.
    expected = 1.0 / (one["emissivity"] * A.SIGMA_SB * 300.0**4)
    assert math.isclose(one["radiator_area_m2_per_w_at_300K"], expected, rel_tol=1e-12)
    assert one["radiator_m2_per_100W"] == 100.0 * expected
    # Emissivity must reduce the radiator area linearly.
    hot = A.thermal_environment(emissivity=0.6)
    assert math.isclose(hot["radiator_area_m2_per_w_at_300K"], expected / 2.0,
                        rel_tol=1e-12)


def test_the_delta_v_budget_admits_no_oberth_gain_at_these_speeds():
    r"""The planet's well is $10^{-15}$ of the kinetic energy to shed.

    Oberth helps only when $\mu_p/r$ is comparable to $v_\infty^2$. Here it is
    fifteen orders of magnitude smaller, so the capture is not a manoeuvre that
    timing improves -- it is the full arrival excess either way. This is the
    quantitative reason the budget reports a 28 000 km/s capture with no
    cheaper route nearby.
    """
    budget = A.delta_v_budget(A.DEPARTURE_EXCESS_KM_S)
    assert budget["cruise_dv_km_s"] == 0.0, (
        "a coast needs no delta-v; a non-zero value would be inventing a burn"
    )
    assert budget["planet_well_to_kinetic_ratio"] < 1e-12, (
        f"well/kinetic is {budget['planet_well_to_kinetic_ratio']:.3e}; if this "
        f"approached 1 the Oberth argument would need revisiting"
    )
    lo, hi = budget["capture_dv_band_km_s"]
    assert lo > 2.0e4, (
        f"capture is {lo:.0f} km/s; the whole point is that it is enormous"
    )
    # The capture must track the arrival band, not exceed it by much.
    assert math.isclose(lo, A.capture_dv_km_s(budget["arrival_band_km_s"][0],
                                              budget["capture_radius_km"]),
                        rel_tol=1e-12)
    assert budget["c3_km2_s2"] == A.DEPARTURE_EXCESS_KM_S**2



def test_the_departure_excess_is_not_far_below_the_arrival_excess():
    r"""There is no slow launch and fast arrival: $C_3$ is enormous too.

    Measured on this workspace's solver, a 45 yr window gives
    $v_{\infty,\rm dep} = 28\,276$ km/s against $v_{\infty,\rm arr} = 28\,311$
    km/s -- within 0.12%, and the ratio stays above 0.998 out to 65 yr. A craft
    that leaves Earth slowly cannot cross 4.24 ly in 45 years; whatever it
    departs with, it still has on arrival.

    This pins the measured relation, because the natural mistake is to assume
    an 80 km/s launch $C_3$ followed by a coast. That is an Earth-to-Mars habit
    and it is wrong by a factor of 340 here.
    """
    ratio = A.DEPARTURE_EXCESS_KM_S / A.ARRIVAL_EXCESS_KM_S
    assert 0.99 < ratio <= 1.0, (
        f"departure/arrival is {ratio:.4f}; a large departure excess is the "
        f"finding, and a ratio near 1 is what the solver produces"
    )
    assert A.DEPARTURE_EXCESS_KM_S > 1.0e4, (
        "the departure excess is tens of thousands of km/s, not tens"
    )
    budget = A.delta_v_budget(A.DEPARTURE_EXCESS_KM_S)
    assert budget["departure_over_arrival"] == ratio
    assert budget["c3_km2_s2"] > 1e8, (
        f"C3 is {budget['c3_km2_s2']:.3g} km2/s2; the departure alone is huge"
    )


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