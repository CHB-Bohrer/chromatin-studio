"""How a promoter's activity depends on its contact probability with an enhancer.

Mean-field response functions and a least-squares fit, used to ask which rule
the Zuin et al. 2022 enhancer-distance data support
(``references/zuin2022``, ``tools/calibration/zuin2022/fit_response.py``).
Nothing here runs a simulation or touches the engine.

Every model is a two-state (telegraph) promoter whose mean output is
``initiation x k_on / (k_on + k_off)``. Mean expression fixes only the ratios
``r = k_on / k_off``, so the parameters are ``top`` (the mean when always on)
and the ratio without (``r0``) and with (``r1``) a permanent contact. The
models differ in how the ratio moves from r0 to r1 with contact probability p:

- ``linear``:  r = r0 + (r1 - r0) p. This is the engine's regulatory-region
  rule, on rate = base x (1 + gain x contact), when contacts come and go much
  faster than the promoter switches.
- ``slow_contact``: the same engine rule when contacts last much longer than
  promoter switching; the mean is then a straight line in p.
- ``hill``:  r = r0 + (r1 - r0) p^h / (c + p^h)  (Zuin 2022, variable-k_on model).
- ``steps``: r = r0 + (r1 - r0) a^n (1 - a) / (1 - a^(n + 1)), a = beta p: the
  enhancer drives n reversible regulatory steps (Zuin 2022, mechanistic model
  in its two-state approximation).
"""

import math

import numpy as np
from scipy.optimize import least_squares

MODELS = {
    # name: (parameter names, lower bounds, upper bounds)
    "linear": (("top", "r0", "r1"), (1e-6, 0.0, 1e-9), (1e4, 1e3, 1e4)),
    "slow_contact": (("top", "r0", "r1"), (1e-6, 0.0, 1e-9), (1e4, 1e3, 1e4)),
    "hill": (("top", "r0", "r1", "c", "h"), (1e-6, 0.0, 1e-9, 1e-9, 0.1), (1e4, 1e3, 1e4, 10.0, 10.0)),
    "steps": (("top", "r0", "r1", "beta"), (1e-6, 0.0, 1e-9, 1e-3), (1e4, 1e3, 1e4, 1e3)),
}


def step_factor(p, beta, steps):
    """Probability that all regulatory steps are complete: a^n (1 - a) / (1 - a^(n + 1))."""
    a = np.asarray(p, dtype=float) * beta
    with np.errstate(divide="ignore", invalid="ignore"):
        value = a ** steps * (1 - a) / (1 - a ** (steps + 1))
    return np.where(np.isclose(a, 1.0), 1.0 / (steps + 1), value)


def mean_expression(model, parameters, p, steps=None):
    """Mean expression at contact probabilities ``p``."""
    p = np.asarray(p, dtype=float)
    top, r0, r1 = parameters[:3]
    if model == "slow_contact":
        return top * ((1 - p) * r0 / (1 + r0) + p * r1 / (1 + r1))
    if model == "linear":
        gate = p
    elif model == "hill":
        c, h = parameters[3:5]
        gate = p ** h / (c + p ** h)
    elif model == "steps":
        if steps is None:
            raise ValueError("The steps model needs the number of regulatory steps.")
        gate = step_factor(p, parameters[3], steps)
    else:
        raise ValueError(f"Unknown model: {model}")
    ratio = r0 + (r1 - r0) * gate
    return top * ratio / (1 + ratio)


def fit(model, p, y, *, steps=None, starts=60, seed=0):
    """Unweighted least-squares fit from many starting points.

    Returns parameters, the residual sum of squares, its root mean square and
    the Akaike criterion ``n ln(SSE / n) + 2 k`` (Gaussian scatter of unknown
    size; k counts the fitted parameters and, for ``steps``, the step number).
    """
    p, y = np.asarray(p, dtype=float), np.asarray(y, dtype=float)
    names, lower, upper = MODELS[model]
    lower, upper = np.asarray(lower), np.asarray(upper)
    rng = np.random.default_rng(seed)
    best = None
    for _ in range(starts):
        start = np.exp(rng.uniform(np.log(np.maximum(lower, 1e-4)), np.log(np.minimum(upper, 1e3))))
        start[0] = y.max() * rng.uniform(1.0, 3.0)
        try:
            result = least_squares(lambda x: mean_expression(model, x, p, steps) - y, start, bounds=(lower, upper),
                                   x_scale="jac")
        except ValueError:
            continue
        if best is None or result.cost < best.cost:
            best = result
    sse = float(2 * best.cost)
    count = len(names) + (1 if model == "steps" else 0)
    return {"model": model, "parameters": dict(zip(names, map(float, best.x))),
            **({"steps": int(steps)} if model == "steps" else {}), "points": int(y.size), "fitted_parameters": count,
            "sse": sse, "rms_residual": math.sqrt(sse / y.size), "aic": y.size * math.log(sse / y.size) + 2 * count}


def fit_steps(p, y, *, max_steps=10, **options):
    """The ``steps`` model with the best integer step number from 1 to ``max_steps``."""
    return min((fit("steps", p, y, steps=n, **options) for n in range(1, max_steps + 1)), key=lambda r: r["sse"])
