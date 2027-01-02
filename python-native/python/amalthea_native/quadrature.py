"""Serial SciPy integration with the modal Cubature.L2 acceptance criterion."""
from dataclasses import dataclass
import math
import operator

import numpy as np
from scipy.integrate import cubature


def _norm(values, multiplier=1.):
    values = np.asarray(values)
    if np.iscomplexobj(values):
        values = np.stack((values.real, values.imag), axis=-1)
    values = np.abs(values).ravel()
    scale = float(np.max(values, initial=0.))
    return (scale * multiplier) * math.sqrt(float(np.sum((values / scale)**2))) if scale else 0.


@dataclass
class _Integral:
    value: np.ndarray
    error: np.ndarray
    error_norm: float
    tolerance: float
    evaluations: int


class _RadialGK21:
    """One-dimensional pilot for pure fixed-geometry Rust projections."""

    def __init__(self, lower, upper):
        from scipy.special import roots_legendre

        # Positive half of the standard QUADPACK dqk21 rule, plus the center.
        x = np.array([.9956571630258081, .9739065285171717, .9301574913557082,
                      .8650633666889845, .7808177265864169, .6794095682990244,
                      .5627571346686047, .4333953941292472, .2943928627014602,
                      .14887433898163122, 0.])
        w = np.array([.011694638867371874, .032558162307964725, .054755896574351995,
                      .07503967481091996, .0931254545836976, .10938715880229764,
                      .12349197626206584, .13470921731147334, .14277593857706009,
                      .14773910490133849, .1494455540029169])
        # Keep SciPy's independently rounded Gauss nodes and summation order.
        gauss, weights = roots_legendre(10)
        nodes = np.concatenate((x, -x[-2::-1], gauss))
        signed = np.concatenate((w, w[-2::-1], -weights))

        def region(a, b):
            half = (b - a) * .5
            return ((nodes + 1.) * half + a)[:, None], signed * half

        mid = (lower + upper) * .5
        self.regions = region(lower, upper), region(lower, mid), region(mid, upper)

    def estimate(self, checked, rtol, atol, accumulate=None):
        def evaluate(region):
            nodes, weights = region
            if accumulate is not None:
                return accumulate(nodes, weights)
            # Count the 21 estimates shared with the 31-node error rule.
            values = checked(nodes, shared=21)
            weighted = values * weights.reshape((-1,) + (1,) * (values.ndim - 1))
            return weighted[:21].sum(axis=0), np.abs(weighted.sum(axis=0))

        whole, left, right = self.regions
        value, error = evaluate(whole)
        # Mirror the initial component check and single split of the SciPy
        # pilot. The caller applies the same global norm and adaptive retries.
        if np.any(error > atol + rtol * np.abs(value)):
            a, ea = evaluate(left)
            b, eb = evaluate(right)
            return a + b, ea + eb
        return value, error


def integrate(function, lower, upper, *, rtol=1e-3, atol=0., maxevals=100_000,
              rule='gk21', batch_size=32, _pilot=None, _accumulate=None):
    """Integrate a batched array callback and enforce one global real/imag norm.

    The callback takes (points, dimensions), returning (points, *field_shape).
    Error estimates are returned with a trailing (real, imaginary) axis.
    Nonconvergence raises instead of returning an unchecked integral.
    """
    lower, upper = np.asarray(lower), np.asarray(upper)
    if (np.iscomplexobj(lower) or np.iscomplexobj(upper) or lower.ndim != 1
            or upper.shape != lower.shape or lower.size not in (1, 2)):
        raise ValueError('integration limits must be matching real 1-D or 2-D bounds')
    lower, upper = lower.astype(float), upper.astype(float)
    if not np.all(np.isfinite([lower, upper])) or np.any(lower >= upper):
        raise ValueError('integration limits must be finite and increasing')
    rtol, atol = float(rtol), float(atol)
    if not math.isfinite(rtol) or not math.isfinite(atol) or min(rtol, atol) < 0 or max(rtol, atol) == 0:
        raise ValueError('quadrature tolerances must be nonnegative with one positive')
    maxevals, batch_size = operator.index(maxevals), operator.index(batch_size)
    if maxevals < 1 or batch_size < 1:
        raise ValueError('quadrature evaluation and batch limits must be positive')
    if rule not in ('gk21', 'gk15', 'genz-malik') or rule == 'genz-malik' and lower.size == 1:
        raise ValueError('unsupported quadrature rule for this dimension')
    evaluations, shape = 0, None

    def reserve(count):
        nonlocal evaluations
        if evaluations + count > maxevals:
            raise RuntimeError(f'modal quadrature exceeded maxevals={maxevals}')
        evaluations += count

    def accumulate(nodes, weights):
        reserve(21 + len(nodes))
        return _accumulate(nodes, weights)

    def checked(points, shared=0):
        nonlocal shape
        reserve(shared)
        parts = []
        for start in range(0, len(points), batch_size):
            batch = points[start:start + batch_size]
            reserve(len(batch))
            supplied = np.asarray(function(np.array(batch, copy=True)))
            if supplied.ndim < 1 or supplied.shape[0] != len(batch) or supplied.size == 0:
                raise ValueError('integrand must return (points, *field_shape)')
            if shape is None:
                shape = supplied.shape[1:]
            if supplied.shape[1:] != shape:
                raise ValueError('integrand changed its field shape')
            # A pilot batch comes from an owned Rust complex array. Its
            # real/imaginary view needs no stacking or ownership transfer.
            if (shared and len(batch) == len(points) and supplied.dtype == np.complex128
                    and supplied.flags.c_contiguous):
                if not np.all(np.isfinite(supplied)):
                    raise ValueError('integrand returned nonfinite values')
                return supplied.view(np.float64).reshape(*supplied.shape, 2)
            value = np.array(supplied, dtype=complex, copy=True)
            if not np.all(np.isfinite(value)):
                raise ValueError('integrand returned nonfinite values')
            parts.append(np.stack((value.real, value.imag), axis=-1))
        return np.concatenate(parts, axis=0)

    # The pilot supplies the global scale without chasing tiny components.
    if _pilot is not None and rule == 'gk21':
        reducer = accumulate if _accumulate is not None and batch_size >= 31 else None
        estimate, error = _pilot.estimate(checked, rtol, atol, reducer)
    else:
        result = cubature(checked, lower, upper, rule=rule, rtol=rtol, atol=atol,
                          max_subdivisions=0, workers=1)
        estimate, error = result.estimate, result.error
    for attempt in range(8):
        value = estimate[..., 0] + 1j * estimate[..., 1]
        if not np.all(np.isfinite(value)) or not np.all(np.isfinite(error)) or np.any(error < 0):
            raise RuntimeError('quadrature returned an invalid estimate or error')
        tolerance = max(atol, _norm(value, rtol))
        error_norm = _norm(error)
        if not math.isfinite(tolerance) or not math.isfinite(error_norm):
            raise RuntimeError('modal quadrature global norm exceeds the finite numeric range')
        if error_norm <= tolerance:
            return _Integral(np.array(value, copy=True), np.array(error, copy=True),
                             error_norm, tolerance, evaluations)
        if attempt == 7 or tolerance == 0:
            break
        component_budget = tolerance / (2 * math.sqrt(error.size))
        if component_budget == 0:
            break
        result = cubature(checked, lower, upper, rule=rule, rtol=0.,
                          atol=component_budget, max_subdivisions=min(4**(attempt+1),maxevals), workers=1)
        estimate, error = result.estimate, result.error
    raise RuntimeError(f'modal quadrature did not meet global L2 tolerance: {error_norm} > {tolerance}')
