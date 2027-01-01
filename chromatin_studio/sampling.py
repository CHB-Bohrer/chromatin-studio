"""Sampling quality: was a run long enough, and how sure is its number?

One shared implementation of the research-grade standard in
``docs/RESEARCH_GRADE.md``. Component studies, calibration scripts and the
audit all call these functions, so that "research grade" means the same
thing everywhere.

The functions only read numbers that a run already produced. They never
touch a simulation, never draw random numbers and import nothing from the
engine. This file is not part of a component study's recorded source hash,
so changing it does not invalidate a run in progress.

Three labels, independent of the evidence level and of pass or fail:

``research_grade``  every criterion of the standard is met or does not apply;
``preliminary``     at least one criterion is not met or was not assessed;
``smoke``           a pipeline test whose numbers are not evidence.

Sources for the thresholds are listed in ``docs/RESEARCH_GRADE.md``.
"""

from __future__ import annotations

import math

import numpy as np
from scipy import stats

STANDARD_VERSION = 1.2      # 1.1 (2026-12-30, owner's choice): smallest relevant difference for time step and size
                            # 1.2 (2027-01-01, owner's choice): with few replicas the limit of a comparison is Student's t

# Thresholds of the standard. Change them only together with
# docs/RESEARCH_GRADE.md and STANDARD_VERSION; a threshold is never changed
# to make one result pass.
BURN_IN_TAU = 5.0            # burn-in of at least 5 relaxation times
PRODUCTION_TAU = 10.0        # production of at least 10 relaxation times per replica
RELAXATION_RUN_TAU = 1.0     # a followed relaxation must be covered at least once
RESOLVED_TAU = 10.0          # a relaxation time counts as measured only in a run this many times longer
RESOLVED_TAU_INT = 50.0      # same for an integrated autocorrelation time (it is biased low in short series)
MIN_REPLICAS = 8             # any quoted number
MIN_REPLICAS_REFERENCE = 16  # a number that something else is fitted to
MAX_Z = 2.0                  # agreement within 2 combined standard errors
MAX_RHAT = 1.1               # split R-hat between replicas (Gelman and Rubin 1992)
MAX_PRECISION_RATIO = 0.5    # standard error at most half the allowed deviation
SMALL_DIFFERENCE = 0.01      # time step and size only: a difference whose bound |d| + 2 SE is under 1% of the value

LABELS = ("research_grade", "preliminary", "smoke")
KINDS = ("steady_state", "relaxation", "paired")
STATUSES = ("met", "not_met", "not_assessed", "not_applicable")
# Criteria that every result must face; they cannot be declared "not applicable".
MANDATORY = ("relaxation_time", "production", "replicas", "provenance")
# Checks that an old run may have documented in words, without the z value asked for now.
RECORDABLE = ("stationarity", "starts", "time_step", "system_size")


# --------------------------------------------------------------------------
# Correlation in time
# --------------------------------------------------------------------------

def _autocovariance(x):
    """Autocovariance of one series at every lag (FFT, unbiased in the lag)."""
    x = np.asarray(x, dtype=float)
    n = x.size
    if n < 2:
        return np.zeros(max(n, 1))
    size = 1 << int(math.ceil(math.log2(2 * n)))
    spectrum = np.fft.rfft(x, size)
    raw = np.fft.irfft(spectrum * np.conjugate(spectrum), size)[:n]
    return raw / (n - np.arange(n))


def _as_replicas(values):
    values = np.asarray(values, dtype=float)
    if values.ndim == 1:
        values = values[None, :]
    if values.ndim != 2:
        raise ValueError("expected one series or an array shaped (replicas, samples)")
    return values


def autocorrelation(values):
    """Normalized autocorrelation of a scalar, pooled over replicas.

    ``values`` is one series or ``(replicas, samples)``. Every replica is
    centred on its own mean, the autocovariances are averaged and then
    normalized, so replicas that have not converged to a common mean do not
    masquerade as a slow decay.
    """
    values = _as_replicas(values)
    covariance = np.mean([_autocovariance(row - row.mean()) for row in values], axis=0)
    if not covariance[0] > 0:
        return np.ones_like(covariance)
    return covariance / covariance[0]


def integrated_time(values, sample_interval=1.0, window=5.0):
    """Integrated autocorrelation time, in the units of ``sample_interval``.

    tau_int = 1/2 + sum of the normalized autocorrelation, summed up to the
    first lag M with M >= window x tau_int(M) (Sokal's automatic window).
    One effectively independent sample is 2 tau_int long.

    A series only a few correlation times long hides its own slowness: once
    each replica is centred on its own mean, the slow part is gone and the
    estimate comes out short. ``resolved`` is therefore True only when the
    window exists and the series is at least 50 tau_int long; otherwise the
    value is a lower bound and counts of independent samples built on it
    are upper bounds.
    """
    values = _as_replicas(values)
    rho = autocorrelation(values)
    samples = values.shape[1]
    running = 0.5 + np.cumsum(rho[1:max(2, samples // 2)])
    lags = np.arange(1, running.size + 1)
    inside = np.nonzero(lags >= window * running)[0]
    if inside.size:
        tau = float(max(running[inside[0]], 0.5))
        resolved = bool(samples >= RESOLVED_TAU_INT * tau)
    else:
        tau = float(max(running.max(initial=0.5), 0.5))
        resolved = False
    return {"tau_int": tau * float(sample_interval), "resolved": resolved,
            "samples_per_independent": 2.0 * tau}


def vector_relaxation(vectors, sample_interval=1.0, level=math.exp(-1.0)):
    """Relaxation time of a vector, for example the separation of two loci.

    ``vectors`` is shaped ``(replicas, samples, pairs, 3)`` (or ``(samples,
    pairs, 3)`` for one replica), production samples only. The normalized
    autocorrelation C(lag) = <v(t) . v(t + lag)> / <v . v> is averaged over
    replicas, pairs and time origins. No mean is removed: by symmetry the
    mean separation vector is zero, and a chain that has not turned over
    must show up as a correlation that does not decay.

    ``tau`` is the time at which C first falls to ``level`` (1/e). For an
    ideal Rouse segment that is 0.8 of its Rouse time. ``resolved`` is True
    only when the series is at least 10 tau long; otherwise tau is reported
    as it was found (or as None when C never reached the level) and the
    result must not be called measured.
    """
    vectors = np.asarray(vectors, dtype=float)
    if vectors.ndim == 3:
        vectors = vectors[None]
    if vectors.ndim != 4 or vectors.shape[-1] != 3:
        raise ValueError("expected vectors shaped (replicas, samples, pairs, 3)")
    replicas, samples, pairs, _ = vectors.shape
    total = np.zeros(samples)
    for replica in range(replicas):
        for pair in range(pairs):
            for axis in range(3):
                total += _autocovariance(vectors[replica, :, pair, axis])
    acf = total / total[0] if total[0] > 0 else np.ones(samples)
    lags = np.arange(samples) * float(sample_interval)
    usable = max(2, samples // 2)       # beyond half the series the estimate is a few origins only
    below = np.nonzero(acf[:usable] <= level)[0]
    duration = (samples - 1) * float(sample_interval)
    if below.size and below[0] > 0:
        k = int(below[0])
        fraction = (acf[k - 1] - level) / (acf[k - 1] - acf[k])
        tau = float((k - 1 + fraction) * sample_interval)
    else:
        tau = None
    resolved = bool(tau is not None and duration >= RESOLVED_TAU * tau)
    return {"tau": tau, "resolved": resolved, "duration": duration,
            "duration_over_tau": None if tau is None else duration / tau,
            "lower_bound": None if tau is not None else duration / 2.0,
            "acf": acf[:usable].tolist(), "lags": lags[:usable].tolist()}


def block_sem(series, minimum_blocks=16):
    """Standard error of the mean of one correlated series by blocking.

    Flyvbjerg and Petersen (1989): pair neighbouring values repeatedly; the
    naive standard error rises with block length until blocks are longer
    than the correlation time and then stays flat. ``converged`` says
    whether a plateau was reached while at least ``minimum_blocks`` blocks
    remained; if not, the largest value is returned and it is a lower bound.
    """
    x = np.asarray(series, dtype=float)
    levels = []
    length = 1
    while x.size >= 2:
        sem = float(np.std(x, ddof=1) / math.sqrt(x.size))
        levels.append({"block_length": length, "blocks": int(x.size), "sem": sem,
                       "sem_error": sem / math.sqrt(2.0 * (x.size - 1))})
        x = 0.5 * (x[: x.size // 2 * 2: 2] + x[1: x.size // 2 * 2: 2])
        length *= 2
    usable = [level for level in levels if level["blocks"] >= minimum_blocks] or levels[:1]
    if not usable:
        return {"sem": None, "converged": False, "levels": []}
    chosen, converged = usable[-1], False
    for current, following in zip(usable, usable[1:]):
        if following["sem"] <= current["sem"] + current["sem_error"]:
            chosen, converged = current, True
            break
    if not converged:
        chosen = max(usable, key=lambda level: level["sem"])
    return {"sem": chosen["sem"], "block_length": chosen["block_length"], "converged": converged,
            "levels": levels}


# --------------------------------------------------------------------------
# Replicas
# --------------------------------------------------------------------------

def replica_stats(values, confidence=0.95):
    """Mean, standard error and confidence interval over independent replicas.

    The interval uses Student's t with n - 1 degrees of freedom.
    ``sem_relative_uncertainty`` is how well the standard error itself is
    known, 1 / sqrt(2 (n - 1)): 71% for 2 replicas, 27% for 8, 18% for 16.
    """
    values = np.asarray(values, dtype=float)
    values = values[np.isfinite(values)]
    n = int(values.size)
    if n == 0:
        return {"mean": None, "sem": None, "n": 0, "ci_low": None, "ci_high": None,
                "sem_relative_uncertainty": None}
    mean = float(values.mean())
    if n == 1:
        return {"mean": mean, "sem": None, "n": 1, "ci_low": None, "ci_high": None,
                "sem_relative_uncertainty": None}
    sem = float(values.std(ddof=1) / math.sqrt(n))
    half = float(stats.t.ppf(0.5 + confidence / 2.0, n - 1)) * sem
    return {"mean": mean, "sem": sem, "n": n, "ci_low": mean - half, "ci_high": mean + half,
            "sem_relative_uncertainty": 1.0 / math.sqrt(2.0 * (n - 1))}


def split_rhat(values):
    """Split R-hat of ``(replicas, samples)``: do the replicas sample one distribution?

    Each replica is cut in half, giving 2 x replicas chains; R-hat compares
    the spread between chain means with the spread inside chains (Gelman and
    Rubin 1992; split form of Vehtari et al. 2021). 1 means agreement.
    Replicas that hold only a few correlation times give values above 1 even
    when converged (about 1 + 1 / (2 x independent samples per half)), which
    is why the standard asks for 1.1 and not 1.01.
    """
    values = _as_replicas(values)
    half = values.shape[1] // 2
    if half < 2:
        return None
    chains = np.concatenate([values[:, :half], values[:, half:2 * half]], axis=0)
    within = float(np.mean(np.var(chains, axis=1, ddof=1)))
    between = float(np.var(chains.mean(axis=1), ddof=1))
    if not within > 0:
        return None
    return math.sqrt(((half - 1) / half * within + between) / within)


def welch_freedom(sem_a, n_a, sem_b, n_b):
    """Degrees of freedom of the difference of two means whose standard errors come from
    ``n_a`` and ``n_b`` replicas (Welch-Satterthwaite). None when a count is missing or
    below 2, or when neither estimate scatters."""
    if n_a is None or n_b is None or int(n_a) < 2 or int(n_b) < 2:
        return None
    a, b = float(sem_a) ** 2, float(sem_b) ** 2
    spread = a * a / (int(n_a) - 1) + b * b / (int(n_b) - 1)
    return (a + b) ** 2 / spread if spread > 0 else None


def z_limit(tests=1, degrees_of_freedom=None):
    """Largest |z| that counts as agreement.

    One observable with many replicas: ``MAX_Z`` standard errors, a two-sided level of
    4.55%. Several observables share that level (Bonferroni). When the standard errors
    come from few replicas they are themselves uncertain and the statistic follows
    Student's t, not the normal distribution: pass the comparison's degrees of freedom
    (replicas - 1 for a drift over replicas, ``welch_freedom`` for two groups) and the
    limit is the t quantile at the same level (version 1.2). Without them the normal
    quantile is used, which is the stricter of the two."""
    tests = max(1, int(tests))
    tail = stats.norm.sf(MAX_Z) / tests
    if degrees_of_freedom is None:
        return MAX_Z if tests == 1 else float(stats.norm.isf(tail))
    freedom = float(degrees_of_freedom)
    if not freedom >= 1:
        raise ValueError("degrees of freedom must be at least 1")
    return float(stats.t.isf(tail, freedom))


def compare(mean_a, sem_a, mean_b, sem_b, n_a=None, n_b=None):
    """Difference of two independent estimates in units of their combined standard error.

    ``n_a`` and ``n_b`` are the numbers of replicas the two standard errors come from;
    with both, the record carries the comparison's ``degrees_of_freedom``."""
    difference = float(mean_a) - float(mean_b)
    combined = math.sqrt(float(sem_a) ** 2 + float(sem_b) ** 2)
    scale = 0.5 * (abs(float(mean_a)) + abs(float(mean_b)))
    return {"difference": difference, "combined_sem": combined,
            "z": difference / combined if combined > 0 else None,
            "relative_difference": difference / scale if scale > 0 else None,
            "relative_combined_sem": combined / scale if scale > 0 else None,
            "degrees_of_freedom": welch_freedom(sem_a, n_a, sem_b, n_b)}


def series_diagnostics(values, sample_interval=1.0):
    """Everything the standard asks of one scalar observable.

    ``values`` is shaped ``(replicas, samples)``, production samples only.
    Errors are over replicas. ``drift_z`` is the mean over replicas of
    (second half minus first half) divided by its standard error over
    replicas; it needs at least 3 replicas.
    """
    values = _as_replicas(values)
    replicas, samples = values.shape
    summary = replica_stats(values.mean(axis=1))
    correlation = integrated_time(values, sample_interval)
    per_independent = correlation["samples_per_independent"]
    half = samples // 2
    drift_z = drift = None
    if replicas >= 3 and half >= 1:
        differences = values[:, half:2 * half].mean(axis=1) - values[:, :half].mean(axis=1)
        spread = float(differences.std(ddof=1) / math.sqrt(replicas))
        drift = float(differences.mean())
        drift_z = drift / spread if spread > 0 else None
    return {**summary, "samples": int(samples), "sample_interval": float(sample_interval),
            "tau_int": correlation["tau_int"], "tau_int_resolved": correlation["resolved"],
            "n_eff": float(replicas * samples / per_independent),
            "n_eff_per_replica": float(samples / per_independent),
            "rhat": split_rhat(values), "drift": drift, "drift_z": drift_z,
            "drift_degrees_of_freedom": None if drift_z is None else int(replicas - 1)}


def equilibrated_separation(separations_kb, taus, burn_in, production):
    """Largest genomic separation a run is equilibrated to.

    Given relaxation times measured at one or more separations, returns the
    largest separation whose relaxation time fits 5 times into the burn-in
    and 10 times into the production. With two or more points tau = a s^b is
    fitted; with one point the Rouse exponent b = 2 is assumed and said so.
    ``extrapolated`` is True when the answer lies outside the measured
    separations.
    """
    s = np.asarray(separations_kb, dtype=float)
    tau = np.asarray(taus, dtype=float)
    keep = np.isfinite(s) & np.isfinite(tau) & (s > 0) & (tau > 0)
    s, tau = s[keep], tau[keep]
    if not s.size:
        return {"equilibrated_to_kb": None, "exponent": None, "prefactor": None, "extrapolated": None,
                "note": "no resolved relaxation time"}
    if s.size >= 2:
        exponent, intercept = np.polyfit(np.log(s), np.log(tau), 1)
        note = "tau = a s^b fitted to the measured relaxation times"
    else:
        exponent, intercept = 2.0, math.log(tau[0]) - 2.0 * math.log(s[0])
        note = "one measured relaxation time; Rouse exponent 2 assumed"
    allowed = min(float(burn_in) / BURN_IN_TAU, float(production) / PRODUCTION_TAU)
    if allowed <= 0 or exponent <= 0:
        return {"equilibrated_to_kb": 0.0, "exponent": float(exponent), "prefactor": float(math.exp(intercept)),
                "extrapolated": None, "note": note}
    answer = float(math.exp((math.log(allowed) - intercept) / exponent))
    return {"equilibrated_to_kb": answer, "exponent": float(exponent), "prefactor": float(math.exp(intercept)),
            "extrapolated": bool(answer < s.min() or answer > s.max()), "note": note}


# --------------------------------------------------------------------------
# Is a check a test?
# --------------------------------------------------------------------------

def check_power(record):
    """Whether one ``components.core.check`` record could have failed.

    ``tested``        the run's standard error is at most half the allowed deviation;
    ``inconclusive``  the standard error is larger than that, or the check passed
                      only through the 3 x SEM allowance: noise, not the model,
                      decided the outcome;
    ``unknown``       the record carries no standard error.
    Returns the verdict and the precision ratio (standard error / allowed deviation).
    """
    sem = record.get("sem")
    if sem is None or record.get("observed") is None:
        return {"verdict": "unknown", "precision_ratio": None}
    sem = abs(float(sem))
    if record.get("rule", "").startswith("inside"):
        low, high = record.get("low"), record.get("high")
        observed = float(record["observed"])
        if low is not None and high is not None:
            allowed = 0.5 * (float(high) - float(low))
        else:                                   # one-sided window: distance to the single edge
            edge = float(low if low is not None else high)
            allowed = abs(observed - edge)
        by_noise = False
    else:
        expected = float(record.get("expected") or 0.0)
        tolerance = record.get("tolerance")
        allowed = abs(expected) * float(0.05 if tolerance is None else tolerance)
        by_noise = bool(record.get("passed")) and float(record.get("deviation", 0.0)) > allowed
    ratio = sem / allowed if allowed > 0 else math.inf
    verdict = "inconclusive" if by_noise or ratio > MAX_PRECISION_RATIO else "tested"
    return {"verdict": verdict, "precision_ratio": ratio if math.isfinite(ratio) else None,
            "passed_by_noise_allowance": by_noise}


# --------------------------------------------------------------------------
# The grade
# --------------------------------------------------------------------------

def _criterion(identifier, status, found=None, required=None, note=None):
    return {"id": identifier, "status": status, "found": found, "required": required, "note": note}


def _limit_text(limit, freedom):
    return f"|z| <= {limit:.2f}" + ("" if freedom is None else f" (Student's t, {float(freedom):.3g} degrees of freedom)")


def _z_criterion(identifier, z, tests, what, freedom=None):
    """|z| within 2 combined standard errors; with several observables the worst
    one is allowed the two-sided 5% level shared among them (Bonferroni). ``freedom``
    is the comparison's degrees of freedom when its errors come from few replicas."""
    if z is None:
        return _criterion(identifier, "not_assessed", required=f"|z| <= {MAX_Z:g}", note=f"{what}: not run")
    tests = max(1, int(tests))
    limit = z_limit(tests, freedom)
    status = "met" if abs(float(z)) <= limit else "not_met"
    return _criterion(identifier, status, found=round(float(z), 3), required=_limit_text(limit, freedom),
                      note=f"{what}; worst of {tests} observable(s)")


def _records_criterion(identifier, checks, tests, what, small_route, freedom=None):
    """One comparison record per headline observable, each against its own limit.

    A record is a ``compare`` result (or any mapping with ``z``), optionally with an
    ``observable`` name and its own ``degrees_of_freedom``; ``freedom`` is used for
    records that carry none. An observable is met when its |z| is within ``z_limit``.

    ``small_route`` (time step and system size, version 1.1): it is also met when the
    difference is clear but small, |relative difference| + 2 relative standard errors
    at most ``SMALL_DIFFERENCE``. A finite time step or system always changes an average
    a little, so a precise enough run would fail a pure test of "no difference"; the
    second route says the change is known and below what matters. Each difference
    accepted that way is returned in ``small_differences`` and belongs next to the number
    wherever it is reported. Starts and drift have no such route: at equilibrium their
    true difference is zero."""
    records = [dict(check) for check in checks]
    if not records:
        return _criterion(identifier, "not_assessed", required=f"|z| <= {MAX_Z:g}", note=f"{what}: not run")
    tests = max(1, int(tests), len(records))
    small, failed, worst, worst_ratio, loosest = [], [], None, -1.0, None
    for index, record in enumerate(records):
        name = str(record.get("observable") or f"observable {index + 1}")
        z = record.get("z")
        own = record.get("degrees_of_freedom")
        own = freedom if own is None else own
        limit = z_limit(tests, own)
        if loosest is None or limit > loosest[0]:
            loosest = (limit, own)
        relative, relative_sem = record.get("relative_difference"), record.get("relative_combined_sem")
        if z is not None and abs(float(z)) / limit > worst_ratio:
            worst, worst_ratio = float(z), abs(float(z)) / limit
        if z is not None and abs(float(z)) <= limit:
            continue
        if z is None and not record.get("difference"):
            continue                                   # identical values with no scatter
        entry = {"observable": name, "z": None if z is None else round(float(z), 3),
                 "relative_difference": None if relative is None else float(relative),
                 "relative_combined_sem": None if relative_sem is None else float(relative_sem)}
        bounded = small_route and relative is not None and relative_sem is not None \
            and abs(float(relative)) + MAX_Z * float(relative_sem) <= SMALL_DIFFERENCE
        (small if bounded else failed).append({**entry, "limit": round(limit, 3)})
    limits = {round(z_limit(tests, freedom if r.get("degrees_of_freedom") is None else r["degrees_of_freedom"]), 2)
              for r in records}
    required = _limit_text(*loosest) if len(limits) == 1 else \
        f"|z| <= each observable's own limit (Student's t, {min(limits):.2f} to {max(limits):.2f})"
    if small_route:
        required += f", or |difference| + {MAX_Z:g} SE <= {100 * SMALL_DIFFERENCE:g}% of the value"
    note = f"{what}; {len(records)} observable(s)"
    if small:
        note += "; clear but small, accepted: " + ", ".join(
            f"{e['observable']} {100 * e['relative_difference']:+.3g}% +/- {100 * e['relative_combined_sem']:.2g}%" for e in small)
    if failed:
        note += "; not met: " + ", ".join(
            e["observable"] + ("" if e["relative_difference"] is None else f" {100 * e['relative_difference']:+.3g}%")
            + ("" if e["z"] is None else f" (z {e['z']:+.2f}, allowed {e['limit']:.2f})") for e in failed)
    record = _criterion(identifier, "not_met" if failed else "met", found=None if worst is None else round(worst, 3),
                        required=required, note=note)
    if small_route:
        record["small_differences"] = [{k: v for k, v in e.items() if k != "limit"} for e in small]
    return record


def _difference_criterion(identifier, checks, tests, what, freedom=None):
    """Time step and system size, from one ``compare`` record per headline observable."""
    return _records_criterion(identifier, checks, tests, what, True, freedom)


def grade(*, kind="steady_state", scale=None, tau=None, tau_source=None, tau_resolved=None,
          burn_in=None, production=None, replicas=None, independent_starts=None, reference=False,
          drift_z=None, start_z=None, rhat=None, timestep_z=None, size_z=None, tests=1,
          timestep_checks=None, size_checks=None, drift_checks=None, start_checks=None,
          drift_freedom=None, start_freedom=None, timestep_freedom=None, size_freedom=None,
          largest_separation_kb=None, wall_onset_kb=None, equilibrated_to_kb=None,
          precision_ratio=None, control_clean=None, provenance_clean=None, not_applicable=None,
          recorded=None):
    """Grade one result against the research-grade standard (``STANDARD_VERSION``).

    Pass what was measured; whatever is left out counts as ``not_assessed``
    and makes the label ``preliminary``. Times (``tau``, ``burn_in``,
    ``production``) share one unit; ``production`` is per replica (per arm
    after the fork for ``kind="paired"``).

    kind            ``steady_state``: an average over a stationary run.
                    ``relaxation``: a transient followed from a prepared start
                    (burn-in, drift and the two-start check do not apply; the
                    run must cover at least one relaxation time and claims
                    stop at the run length).
                    ``paired``: baseline, control and perturbed arms forked
                    from one equilibrated start; errors are over replicas of
                    the paired difference and the control arm must be clean.
    tau_source      ``measured`` (from this run or a longer one, see
                    ``vector_relaxation``), ``analytical`` (a rate the model
                    fixes exactly, for example a configured residence time) or
                    ``assumed`` (a scaling estimate; never research grade).
    reference       True when another calibration is fitted to this number
                    (16 replicas instead of 8).
    drift_z, start_z, timestep_z, size_z
                    worst |z| over the headline observables for: second half
                    against first half; two families of starting states; half
                    the time step (and half the reaction interval); doubled
                    chain or environment. ``tests`` is how many observables
                    the worst one was picked from.
    timestep_checks, size_checks
                    instead of ``timestep_z`` / ``size_z``: one ``compare``
                    record per headline observable (with an ``observable``
                    name). Each is met within the z limit, or when its
                    difference is clear but its bound, |relative difference|
                    + 2 standard errors, is at most ``SMALL_DIFFERENCE`` (1%).
                    Differences accepted the second way are listed in the
                    block as ``small_differences``; print them with the number.
    drift_freedom, start_freedom, timestep_freedom, size_freedom
                    degrees of freedom of the comparison behind the matching z
                    (version 1.2): replicas - 1 for a drift over replicas
                    (``series_diagnostics`` returns it), ``welch_freedom`` for
                    two groups of replicas (``compare`` returns it when given the
                    replica counts). The limit is then Student's t at the same
                    level (``z_limit``). Left out, the normal limit applies,
                    which is stricter and exact only for many replicas.
    drift_checks, start_checks
                    instead of ``drift_z`` / ``start_z``: one record per headline
                    observable with ``z`` and its own ``degrees_of_freedom``
                    (they differ between observables for two groups), each
                    judged against its own limit. No small-difference route.
    largest_separation_kb, wall_onset_kb
                    alternative to ``size_z``: the claim stays below the
                    separation where the confining wall changes distances.
    precision_ratio largest (standard error / allowed deviation) over the
                    headline checks; at most 0.5 (see ``check_power``).
    not_applicable  ``{criterion id: reason}`` for criteria that cannot apply.
    recorded        ``{criterion id: what was done}`` for a drift, two-start,
                    time-step or size check that an earlier run documented
                    without the z value this standard asks for. It counts as
                    met and stays visible as ``found = "recorded"``. For the
                    audit of old results only; new runs pass the z values.

    Returns a JSON-serializable block for ``summary["sampling"]``.
    """
    if kind not in KINDS:
        raise ValueError(f"kind must be one of {KINDS}")
    waived = dict(not_applicable or {})
    for identifier, reason in waived.items():
        if identifier in MANDATORY:
            raise ValueError(f"criterion '{identifier}' applies to every result")
        if not str(reason).strip():
            raise ValueError(f"'{identifier}' needs a reason to be not applicable")
    documented = dict(recorded or {})
    for identifier, what in documented.items():
        if identifier not in RECORDABLE:
            raise ValueError(f"'{identifier}' cannot be met by a record; pass its value")
        if not str(what).strip():
            raise ValueError(f"'{identifier}' needs a description of the recorded check")
    if kind == "relaxation":
        for identifier in ("burn_in", "stationarity", "starts"):
            waived.setdefault(identifier, "a relaxation is followed from its prepared start")
    if kind != "paired":
        waived.setdefault("control", "no paired control arm in this design")

    criteria = []

    # 1. Relaxation time: measured, not assumed.
    if tau is None or tau_source is None:
        criteria.append(_criterion("relaxation_time", "not_assessed", required="measured",
                                   note="no relaxation time given"))
    elif tau_source == "assumed":
        criteria.append(_criterion("relaxation_time", "not_met", found="assumed", required="measured",
                                   note="a scaling estimate is not a measurement"))
    elif tau_source == "measured" and not tau_resolved:
        criteria.append(_criterion("relaxation_time", "not_met", found="not resolved", required="measured",
                                   note=f"needs a run of at least {RESOLVED_TAU:g} relaxation times"))
    elif tau_source in ("measured", "analytical"):
        criteria.append(_criterion("relaxation_time", "met", found=float(tau), required=tau_source))
    else:
        raise ValueError("tau_source must be 'measured', 'analytical' or 'assumed'")

    def length(identifier, value, factor, what):
        if identifier in waived:
            return _criterion(identifier, "not_applicable", note=waived[identifier])
        if value is None or tau is None:
            return _criterion(identifier, "not_assessed", required=f">= {factor:g} tau", note=what)
        ratio = float(value) / float(tau)
        return _criterion(identifier, "met" if ratio >= factor else "not_met", found=round(ratio, 3),
                          required=f">= {factor:g} tau", note=what)

    # 2. Burn-in.
    criteria.append(length("burn_in", burn_in, BURN_IN_TAU, "burn-in in relaxation times"))
    # 3. Production.
    needed = RELAXATION_RUN_TAU if kind == "relaxation" else PRODUCTION_TAU
    criteria.append(length("production", production, needed, "production per replica in relaxation times"))

    # 4. Replicas.
    required_replicas = MIN_REPLICAS_REFERENCE if reference else MIN_REPLICAS
    if replicas is None:
        criteria.append(_criterion("replicas", "not_assessed", required=required_replicas))
    else:
        enough = int(replicas) >= required_replicas
        if not enough:
            note = "too few independent replicas"
        elif independent_starts is None:
            note = "independence of the starting states not stated"
        elif not independent_starts:
            note = "replicas share a starting state"
        else:
            note = "own seed and own starting state each"
        status = "met" if enough and independent_starts else "not_met" if not enough or independent_starts is False \
            else "not_assessed"
        criteria.append(_criterion("replicas", status, found=int(replicas), required=required_replicas, note=note))

    # 2b. Stationarity and independence of the start.
    if "stationarity" in waived:
        criteria.append(_criterion("stationarity", "not_applicable", note=waived["stationarity"]))
    elif "stationarity" in documented and drift_z is None:
        criteria.append(_criterion("stationarity", "met", found="recorded", note=documented["stationarity"]))
    else:
        record = _records_criterion("stationarity", drift_checks, tests, "second half against first half", False,
                                    drift_freedom) if drift_checks is not None else \
            _z_criterion("stationarity", drift_z, tests, "second half against first half", drift_freedom)
        if rhat is not None and record["status"] == "met" and float(rhat) > MAX_RHAT:
            record.update(status="not_met", note=f"split R-hat {float(rhat):.3f} above {MAX_RHAT:g}")
        criteria.append(record)
    if "starts" in waived:
        criteria.append(_criterion("starts", "not_applicable", note=waived["starts"]))
    elif start_checks is not None:
        criteria.append(_records_criterion("starts", start_checks, tests, "two families of starting states", False,
                                           start_freedom))
    elif "starts" in documented and start_z is None:
        criteria.append(_criterion("starts", "met", found="recorded", note=documented["starts"]))
    else:
        criteria.append(_z_criterion("starts", start_z, tests, "two families of starting states", start_freedom))

    # 5. Time step.
    if "time_step" in waived:
        criteria.append(_criterion("time_step", "not_applicable", note=waived["time_step"]))
    elif timestep_checks is not None:
        criteria.append(_difference_criterion("time_step", timestep_checks, tests,
                                              "half the time step and reaction interval", timestep_freedom))
    elif "time_step" in documented and timestep_z is None:
        criteria.append(_criterion("time_step", "met", found="recorded", note=documented["time_step"]))
    else:
        criteria.append(_z_criterion("time_step", timestep_z, tests, "half the time step and reaction interval",
                                     timestep_freedom))

    # 6. System size.
    if "system_size" in waived:
        criteria.append(_criterion("system_size", "not_applicable", note=waived["system_size"]))
    elif size_checks is not None:
        criteria.append(_difference_criterion("system_size", size_checks, tests, "doubled chain or environment",
                                              size_freedom))
    elif size_z is not None:
        criteria.append(_z_criterion("system_size", size_z, tests, "doubled chain or environment", size_freedom))
    elif "system_size" in documented:
        criteria.append(_criterion("system_size", "met", found="recorded", note=documented["system_size"]))
    elif largest_separation_kb is not None and wall_onset_kb is not None:
        inside = float(largest_separation_kb) <= float(wall_onset_kb)
        criteria.append(_criterion("system_size", "met" if inside else "not_met",
                                   found=float(largest_separation_kb), required=f"<= {float(wall_onset_kb):g} kb",
                                   note="largest separation used against the measured wall onset"))
    else:
        criteria.append(_criterion("system_size", "not_assessed", required="doubled size within 2 SE, "
                                   "or claim below the wall onset"))

    # 7. Precision: could the check have failed?
    if "precision" in waived:
        criteria.append(_criterion("precision", "not_applicable", note=waived["precision"]))
    elif precision_ratio is None:
        criteria.append(_criterion("precision", "not_assessed", required=f"<= {MAX_PRECISION_RATIO:g}"))
    else:
        criteria.append(_criterion("precision", "met" if float(precision_ratio) <= MAX_PRECISION_RATIO else "not_met",
                                   found=round(float(precision_ratio), 3), required=f"<= {MAX_PRECISION_RATIO:g}",
                                   note="standard error over allowed deviation, worst headline check"))

    # Paired designs: the control arm.
    if "control" in waived:
        criteria.append(_criterion("control", "not_applicable", note=waived["control"]))
    elif control_clean is None:
        criteria.append(_criterion("control", "not_assessed", required="clean"))
    else:
        criteria.append(_criterion("control", "met" if control_clean else "not_met", found=bool(control_clean),
                                   required="clean", note="unperturbed arm passes no more entries than the "
                                   "false-discovery rate allows"))

    # 8. Provenance.
    if provenance_clean is None:
        criteria.append(_criterion("provenance", "not_assessed", required="frozen merged source, seeds, backend"))
    else:
        criteria.append(_criterion("provenance", "met" if provenance_clean else "not_met",
                                   found=bool(provenance_clean), required="frozen merged source, seeds, backend"))

    unmet = [c["id"] for c in criteria if c["status"] in ("not_met", "not_assessed")]
    if scale == "smoke":
        label = "smoke"
    elif unmet:
        label = "preliminary"
    else:
        label = "research_grade"

    if equilibrated_to_kb is None and largest_separation_kb is not None and not unmet:
        equilibrated_to_kb = float(largest_separation_kb)
    small = [{"criterion": c["id"], **entry} for c in criteria for entry in c.get("small_differences", ())]
    accepted = "; ".join(f"{e['criterion'].replace('_', ' ')} changes {e['observable']} by "
                         f"{100 * e['relative_difference']:+.3g}% +/- {100 * e['relative_combined_sem']:.2g}%" for e in small)
    reasons = "; ".join(f"{c['id']} {c['status'].replace('_', ' ')}"
                        + (f" ({c['found']} found, {c['required']} required)" if c["found"] is not None else "")
                        for c in criteria if c["id"] in unmet)
    return {"standard_version": STANDARD_VERSION, "label": label, "kind": kind, "scale": scale,
            "tau": None if tau is None else float(tau), "tau_source": tau_source,
            "equilibrated_to_kb": None if equilibrated_to_kb is None else float(equilibrated_to_kb),
            "largest_separation_kb": None if largest_separation_kb is None else float(largest_separation_kb),
            "unmet": unmet, "summary": f"{label.replace('_', ' ')}" + (f": {reasons}" if reasons else "")
            + (f" [{accepted}, accepted as below {100 * SMALL_DIFFERENCE:g}%]" if accepted else ""),
            "small_differences": small, "criteria": criteria}
