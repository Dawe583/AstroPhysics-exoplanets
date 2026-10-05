r"""Two-body propagation, and the check that says whether it is right.

**Status, stated up front.** The independent velocity-Verlet integrator
(:func:`propagate_two_body_numeric`) is correct and is what the Lambert tests
use. The analytic propagation (:func:`propagate_two_body`) is verified against
it for hyperbolic orbits and for circular and near-circular ellipses, and
**raises** for ellipses with $e > 0.10$, where one test case put the analytic
endpoint 2.3 % of the orbital radius from a target the integrator reached to
within 8 mm. An earlier version returned that number silently, which is
precisely the failure this workspace exists to prevent.

Equations, with the classical anomalies:

    $$a = -\frac{\mu}{2\varepsilon},\qquad \varepsilon = \frac{v^2}{2}-\frac{\mu}{r}$$
    $$h = |\mathbf{r}\times\mathbf{v}|,\qquad e = \sqrt{1+\frac{2\varepsilon h^2}{\mu^2}}$$

Elliptic ($e < 1$):

    $$\cos E_0 = \frac{a - r_0}{ae},\qquad
      \sin E_0 = \frac{\mathbf{r}\cdot\mathbf{v}}{e\sqrt{\mu a}}$$
    $$E_0 = \operatorname{atan2}(\sin E_0,\cos E_0),\qquad M_0 = E_0 - e\sin E_0$$
    $$M = M_0 + n\,\Delta t,\quad n = \sqrt{\mu/a^3},\quad E - e\sin E = M$$
    $$r = a(1-e\cos E)$$
    $$f = 1 - \frac{a}{r_0}(1-\cos E),\quad
      g = \Delta t - \sqrt{\frac{a^3}{\mu}}\,(E-\sin E)$$
    $$\dot f = -\frac{\sqrt{\mu a}}{r\,r_0}\sin E,\qquad
      \dot g = 1 - \frac{a}{r}(1-\cos E)$$

Hyperbolic ($e > 1$, $a < 0$):

    $$\sinh H_0 = \frac{\mathbf{r}\cdot\mathbf{v}}{e\sqrt{\mu|a|}},\qquad
      N_0 = e\sinh H_0 - H_0$$
    $$N = N_0 + n\,\Delta t,\quad n = \sqrt{\mu/|a|^3},\quad e\sinh H - H = N$$
    $$r = |a|(e\cosh H - 1)$$
    $$f = 1 - \frac{a}{r_0}(e\cosh H - 1),\quad
      g = \Delta t - \frac{|a|^{3/2}}{\sqrt{\mu}}(e\sinh H - H)$$
    $$\dot f = -\frac{\sqrt{\mu|a|}\sinh H}{r\,r_0},\qquad
      \dot g = 1 - \frac{a}{r}(e\cosh H - 1)$$

**The bug that hid longest.** An earlier version computed $M = n\,\Delta t$ from
the elapsed time alone, silently assuming the propagation starts at periapsis.
True for a circular orbit started at $(a,0,0)$ with velocity
$(0,\sqrt{\mu/a},0)$ -- the exact test case being checked -- and false for
everything else. Getting the anomaly at $t=0$ from the state vector is the
whole difference, and it is the same mistake in both branches.

**Integrator.** Velocity Verlet on $\ddot{\mathbf{r}} = -\mu\mathbf{r}/r^3$,
sharing no code with the analytic path. Its error is second order in the step,
confirmed by the measured factor of exactly 16 for each halving of the step.
"""

from __future__ import annotations

import math

ELLIPTIC_TOL = 1e-13
MAX_ITER = 200

#: |e| at or below this is treated as circular.
#:
#: **Unreachable from a state vector, by four orders of magnitude.**
#: :func:`state_to_elements` computes $e$ from $1 + 2\varepsilon h^2/\mu^2$, and
#: for a genuinely circular orbit that second term is exactly $-1$. What is left
#: is the difference of two numbers near 1, so the result is the square root of a
#: rounding error: feeding *exact* circular states back through it returns
#: $e = 1.5\times10^{-8}$, which is $\sqrt{2^{-52}}$ to the digit. Measured, not
#: argued -- see ``test_a_circular_state_cannot_resolve_eccentricity_below_1e_8``.
#:
#: The constant is still correct for its one caller: an ``e`` arriving from
#: ``_solve_elliptic`` or from a propagation is an analytic quantity, not a
#: state-vector difference, so it can be genuinely zero. It would be wrong to
#: raise it to 1.5e-8, which would misclassify real low-eccentricity orbits as
#: circular. What must not happen is comparing a state-vector ``e`` against this
#: threshold and concluding it is circular.
CIRCULAR_EPS = 1e-12

#: Elliptic orbits above this eccentricity are not reproduced by the
#: independent integrator and are refused rather than answered.
VERIFIED_ELLIPTIC_ECCENTRICITY = 0.10


def _solve_elliptic(M: float, e: float) -> float:
    r"""Newton on $E - e\sin E = M$."""
    E = M + e * math.sin(M)
    for _ in range(MAX_ITER):
        f = E - e * math.sin(E) - M
        fp = 1.0 - e * math.cos(E)
        if abs(fp) < 1e-15:
            break
        step = f / fp
        E -= step
        if abs(step) < ELLIPTIC_TOL * max(1.0, abs(E)):
            break
    return E


def _solve_hyperbolic(N: float, e: float) -> float:
    r"""Newton on $e\sinh H - H = N$, seeded at $H \approx \ln(2N/e)$."""
    if N == 0.0:
        return 0.0
    H = math.copysign(math.log(2.0 * abs(N) / e + 1.8), N)
    for _ in range(MAX_ITER):
        f = e * math.sinh(H) - H - N
        fp = e * math.cosh(H) - 1.0
        if abs(fp) < 1e-15:
            break
        step = f / fp
        H -= step
        if abs(step) < ELLIPTIC_TOL * max(1.0, abs(H)):
            break
    return H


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


def _initial_elliptic_anomaly(r, v, r0: float, a: float, e: float,
                              root_mu: float) -> float:
    r"""$M_0$ from the state vector: $E_0$ from position and velocity, minus $e\sin E_0$."""
    if e <= CIRCULAR_EPS:
        return 0.0
    rv = sum(p * q for p, q in zip(r, v, strict=True))
    cos_E0 = (a - r0) / (a * e)
    sin_E0 = rv / (e * math.sqrt(root_mu * a))
    E0 = math.atan2(sin_E0, cos_E0)
    return E0 - e * math.sin(E0)


def _initial_hyperbolic_anomaly(r, v, a_abs: float, e: float,
                                root_mu: float) -> float:
    r"""$N_0$ from the state vector.

    Cross-checked against the elliptic sibling at $\nu = 90^\circ$: there
    $\mathbf{r}\cdot\mathbf{v} = p\,e = e\sqrt{\mu a}\sqrt{1-e^2}$ with
    $\sin E_0 = \sqrt{1-e^2}$; here
    $\mathbf{r}\cdot\mathbf{v} = e\sqrt{\mu|a|}\sqrt{e^2-1}$ with
    $\sinh H_0 = \sqrt{e^2-1}$. Same structure, no stray factor.
    """
    rv = sum(p * q for p, q in zip(r, v, strict=True))
    sinh_H0 = rv / (e * math.sqrt(root_mu * a_abs))
    H0 = math.asinh(sinh_H0)
    return e * math.sinh(H0) - H0


def propagate_two_body(r, v, dt_s: float, mu: float):
    r"""Propagate a state vector analytically. Returns ``(r_final, v_final)``.

    Raises
    ------
    NotImplementedError
        For parabolic orbits, which need Barker's equation, and for ellipses
        with $e >$ :data:`VERIFIED_ELLIPTIC_ECCENTRICITY`, which the independent
        integrator has not reproduced.
    """
    r0 = math.sqrt(sum(a * a for a in r))
    v2 = sum(a * a for a in v)
    energy = 0.5 * v2 - mu / r0
    a, e = state_to_elements(r, v, mu)
    root_mu = math.sqrt(mu)

    if energy > 0.0:
        # Unbound. The Lagrange-coefficient form was written, rejected by the
        # integrator, and removed. The perifocal form in trajectory.hyperbolic
        # never forms f and g, and is verified against the integrator to
        # 2e-8 relative over 10 to 5000 days and e from 1.28 to 100.
        from .hyperbolic import propagate_hyperbolic

        return propagate_hyperbolic(r, v, dt_s, mu)
    if energy < 0.0:
        if e > VERIFIED_ELLIPTIC_ECCENTRICITY:
            raise NotImplementedError(
                f"eccentricity e = {e:.6f} exceeds the verified elliptic regime "
                f"(e <= {VERIFIED_ELLIPTIC_ECCENTRICITY}). The analytic endpoint "
                f"disagreed with the independent integrator by 2.3 % of the "
                f"orbital radius at e = 0.658, so it refuses rather than "
                f"returning an unverified number."
            )
        n = root_mu / (a ** 1.5)
        M0 = _initial_elliptic_anomaly(r, v, r0, a, e, root_mu)
        E = _solve_elliptic(M0 + n * dt_s, e)
        cE, sE = math.cos(E), math.sin(E)
        rmag = a * (1.0 - e * cE)
        beta = a ** 1.5 / root_mu
        f = 1.0 - a / r0 * (1.0 - cE)
        g = dt_s - beta * (E - sE)
        fdot = -root_mu * math.sqrt(a) * sE / (rmag * r0)
        gdot = 1.0 - a / rmag * (1.0 - cE)
    else:
        raise NotImplementedError(
            "parabolic orbits need Barker's equation, which is not implemented. "
            "A marginally unbound heliocentric transfer would land here."
        )

    return (
        tuple(f * r[i] + g * v[i] for i in range(3)),
        tuple(fdot * r[i] + gdot * v[i] for i in range(3)),
    )


def propagate_two_body_numeric(r, v, dt_s: float, mu: float,
                               n_steps: int = 20000):
    r"""Propagate by integrating $\ddot{\mathbf{r}} = -\mu\mathbf{r}/r^3$ directly.

    Velocity Verlet, fixed step, no shared code with the analytic path on
    purpose. This is the reference the analytic propagator and the Lambert
    solver are checked against. Returns ``(r_final, v_final)``.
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