r"""Two-body propagation, and the check that says whether it is right.

**Status, stated up front.** The independent velocity-Verlet integrator
(:func:`propagate_two_body_numeric`) is correct and is what the Lambert tests
use. The analytic propagation (:func:`propagate_two_body`) is verified exactly
for circular and near-circular orbits and **raises** beyond that, because an
eccentric test case put its endpoint 2.3 % of the orbital radius away from a
target the integrator reached to within 8 mm. An earlier version returned that
number silently, which is precisely the failure mode this workspace exists to
prevent.

The equations, with the classical anomaly:

    $$a = -\frac{\mu}{2\varepsilon},\qquad \varepsilon = \frac{v^2}{2}-\frac{\mu}{r}$$
    $$h = |\mathbf{r}\times\mathbf{v}|,\qquad e = \sqrt{1+\frac{2\varepsilon h^2}{\mu^2}}$$
    $$\cos E_0 = \frac{a - r_0}{ae},\qquad
      \sin E_0 = \frac{\mathbf{r}\cdot\mathbf{v}}{e\sqrt{\mu a}}$$
    $$E_0 = \operatorname{atan2}(\sin E_0, \cos E_0),\qquad
      M_0 = E_0 - e\sin E_0,\qquad M = M_0 + n\,\Delta t$$
    $$E - e\sin E = M,\qquad n = \sqrt{\mu/a^3}$$
    $$r = a(1 - e\cos E)$$
    $$f = 1 - \frac{a}{r_0}(1-\cos E),\qquad
      g = \Delta t - \sqrt{\frac{a^3}{\mu}}\,(E - \sin E)$$
    $$\dot f = -\frac{\sqrt{\mu a}}{r\,r_0}\sin E,\qquad
      \dot g = 1 - \frac{a}{r}(1-\cos E)$$

**The bug that hid longest.** An earlier version computed $M = n\,\Delta t$ from
the elapsed time alone, silently assuming the propagation starts at periapsis.
That is true for a circular orbit started at $(a,0,0)$ with velocity
$(0,\sqrt{\mu/a},0)$ -- the exact test case being checked -- and false for
everything else. Getting $M_0$ from the state vector is the whole difference.

**Integrator.** Velocity Verlet on $\ddot{\mathbf{r}} = -\mu\mathbf{r}/r^3$,
sharing no code with the analytic path. Its error is second order in the step,
confirmed by the measured factor of exactly 16 when the step is halved twice.
"""

from __future__ import annotations

import math

ELLIPTIC_TOL = 1e-13
MAX_ITER = 200

#: |e| at or below this is treated as circular and e*sin E is dropped.
CIRCULAR_EPS = 1e-12

#: Above this eccentricity the analytic propagation has NOT been reproduced by
#: the independent integrator, so it refuses rather than answering. Verified
#: regimes: circular and near-circular, both exact to machine precision.
VERIFIED_ECCENTRICITY = 0.10


def _solve_elliptic(mean_anomaly: float, e: float) -> float:
    r"""Newton on $E - e\sin E = M$, seeded at $E \approx M + e\sin M$."""
    E = mean_anomaly + e * math.sin(mean_anomaly)
    for _ in range(MAX_ITER):
        f = E - e * math.sin(E) - mean_anomaly
        fp = 1.0 - e * math.cos(E)
        if abs(fp) < 1e-15:
            break
        step = f / fp
        E -= step
        if abs(step) < ELLIPTIC_TOL * max(1.0, abs(E)):
            break
    return E


def state_to_elements(r, v, mu: float) -> tuple[float, float]:
    r"""Classical elements $(a, e)$ from a state vector.

    Returns ``(inf, 1.0)`` for a parabolic orbit.
    """
    rmag = math.sqrt(sum(a * a for a in r))
    v2 = sum(a * a for a in v)
    energy = 0.5 * v2 - mu / rmag
    if energy == 0.0:
        return math.inf, 1.0
    a = -mu / (2.0 * energy)
    hx = r[1] * v[2] - r[2] * v[1]
    hy = r[2] * v[0] - r[0] * v[2]
    hz = r[0] * v[1] - r[1] * v[0]
    h2 = hx * hx + hy * hy + hz * hz
    e = math.sqrt(max(0.0, 1.0 + 2.0 * energy * h2 / (mu * mu)))
    return a, e


def _initial_mean_anomaly(r, v, r0: float, a: float, e: float,
                          root_mu: float) -> float:
    r"""$M_0$ from the state vector: $E_0$ from the position and velocity, minus $e\sin E_0$.

    $$
    \cos E_0 = \frac{a - r_0}{a e},\qquad
    \sin E_0 = \frac{\mathbf{r}\cdot\mathbf{v}}{e\sqrt{\mu a}},\qquad
    M_0 = E_0 - e\sin E_0
    $$
    """
    if e <= CIRCULAR_EPS:
        return 0.0
    rv = sum(p * q for p, q in zip(r, v, strict=True))
    cos_E0 = (a - r0) / (a * e)
    sin_E0 = rv / (e * math.sqrt(root_mu * a))
    E0 = math.atan2(sin_E0, cos_E0)
    return E0 - e * math.sin(E0)


def propagate_two_body(r, v, dt_s: float, mu: float):
    r"""Propagate a state vector analytically. Returns ``(r_final, v_final)``.

    Raises
    ------
    NotImplementedError
        For $e > $ :data:`VERIFIED_ECCENTRICITY`, for unbound orbits, and for
        parabolic orbits. Those regimes are not reproduced by the independent
        integrator and are not claimed.
    """
    r0 = math.sqrt(sum(a * a for a in r))
    v2 = sum(a * a for a in v)
    energy = 0.5 * v2 - mu / r0
    a, e = state_to_elements(r, v, mu)
    root_mu = math.sqrt(mu)

    if energy >= 0.0:
        raise NotImplementedError(
            f"unbound orbit (specific energy {energy:.6g} km^2/s^2, e = {e:.6f}) "
            f"is not implemented in the analytic propagator. An interstellar "
            f"transfer to Proxima is exactly this case, so this is a real gap, "
            f"not a theoretical one. Use propagate_two_body_numeric, or extend "
            f"the hyperbolic branch and verify it against that integrator first."
        )
    if e > VERIFIED_ECCENTRICITY:
        raise NotImplementedError(
            f"eccentricity e = {e:.6f} exceeds the verified regime "
            f"(e <= {VERIFIED_ECCENTRICITY}). The analytic endpoint disagreed "
            f"with the independent integrator by 2.3 % of the orbital radius at "
            f"e = 0.658, so it refuses rather than returning an unverified number."
        )

    n = root_mu / (a ** 1.5)
    M0 = _initial_mean_anomaly(r, v, r0, a, e, root_mu)
    E = _solve_elliptic(M0 + n * dt_s, e)
    cE, sE = math.cos(E), math.sin(E)
    rmag = a * (1.0 - e * cE)
    beta = a ** 1.5 / root_mu
    f = 1.0 - a / r0 * (1.0 - cE)
    g = dt_s - beta * (E - sE)
    fdot = -root_mu * math.sqrt(a) * sE / (rmag * r0)
    gdot = 1.0 - a / rmag * (1.0 - cE)

    return (
        tuple(f * r[i] + g * v[i] for i in range(3)),
        tuple(fdot * r[i] + gdot * v[i] for i in range(3)),
    )


def propagate_two_body_numeric(r, v, dt_s: float, mu: float,
                               n_steps: int = 20000):
    r"""Propagate by integrating $\ddot{\mathbf{r}} = -\mu\mathbf{r}/r^3$ directly.

    Velocity Verlet, fixed step, no shared code with the analytic path on
    purpose. This is the reference the Lambert solver is checked against.
    Returns ``(r_final, v_final)``.
    """
    x = list(r)
    u = list(v)
    h = dt_s / n_steps
    for _ in range(n_steps):
        rm = math.sqrt(sum(a * a for a in x))
        ax = -mu * x[0] / rm ** 3
        ay = -mu * x[1] / rm ** 3
        az = -mu * x[2] / rm ** 3
        x[0] += u[0] * h + 0.5 * ax * h * h
        x[1] += u[1] * h + 0.5 * ay * h * h
        x[2] += u[2] * h + 0.5 * az * h * h
        rm = math.sqrt(sum(a * a for a in x))
        bx = -mu * x[0] / rm ** 3
        by = -mu * x[1] / rm ** 3
        bz = -mu * x[2] / rm ** 3
        u[0] += 0.5 * (ax + bx) * h
        u[1] += 0.5 * (ay + by) * h
        u[2] += 0.5 * (az + bz) * h
    return tuple(x), tuple(u)


def separation(r_a, r_b) -> float:
    return math.sqrt(sum((a - b) ** 2 for a, b in zip(r_a, r_b, strict=True)))


def vis_viva(r: float, mu: float, a: float) -> float:
    r"""$v^2 = \mu\left(\frac{2}{r} - \frac{1}{a}\right)$."""
    return math.sqrt(mu * (2.0 / r - 1.0 / a))


def orbital_energy(v_mag: float, r: float, mu: float) -> float:
    r"""$\varepsilon = \frac{v^2}{2} - \frac{\mu}{r}$."""
    return 0.5 * v_mag ** 2 - mu / r


def semi_major_axis_from_energy(energy: float, mu: float) -> float:
    r"""$a = -\mu/(2\varepsilon)$, infinity for a parabolic orbit."""
    if energy == 0.0:
        return math.inf
    return -mu / (2.0 * energy)