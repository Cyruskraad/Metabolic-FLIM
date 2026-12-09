"""Optional synthetic TCSPC arrivals and independent pooled-decay fitting.

All time parameters are in nanoseconds. The nominal laser period (25 ns),
histogram width (0.080 ns), and channel IRF FWHMs (0.160/0.240 ns) follow the
companion manuscript's reported settings. The thesis lists different detector
assignments and a wider measured standard response, so the Gaussian IRF is a
synthetic preset with an explicit width override. The 2 ns time origin is synthetic.
The default has no added background. The full period is
retained, including a 40 ps last bin at the nominal timing. Pile-up, dead time,
and detector afterpulsing are excluded from this low-count model.

The simulator accepts realized pixel event counts. Its pre-exponential short
fraction is the relative amplitude at excitation, equivalent to A_rel(0)
when the short component is first. The sampling probability is proportional
to amplitude times lifetime. The fitting path calculates integrated bin
probabilities analytically and fits one homogeneous pooled decay at a time.
"""

import argparse
from dataclasses import dataclass
import json
from pathlib import Path

import numpy as np
from scipy.optimize import minimize, minimize_scalar
from scipy.special import log_ndtr, ndtr


PERIOD_NS = 25.0
BIN_WIDTH_NS = 0.080
IRF_CENTER_NS = 2.0
IRF_FWHM_NS = {"NADH": 0.160, "FAD": 0.240}
BACKGROUND_FRACTION = 0.0
_FIT_BOUNDS = (
    (0.0, 1.0),
    (0.001, 3.0),
    (0.020, 12.0),
)  # area fraction, short lifetime, lifetime gap
_VALIDATION_TRUTH = {"NADH": (0.80, 0.45, 3.20), "FAD": (0.70, 0.40, 2.60)}


def _timing(channel, period_ns, bin_width_ns, irf_center_ns, irf_fwhm_ns):
    if channel not in IRF_FWHM_NS:
        raise ValueError("channel must be NADH or FAD")
    fwhm_ns = IRF_FWHM_NS[channel] if irf_fwhm_ns is None else irf_fwhm_ns
    if (
        not np.isfinite([period_ns, bin_width_ns, irf_center_ns, fwhm_ns]).all()
        or not 0 < bin_width_ns <= period_ns
        or fwhm_ns <= 0
    ):
        raise ValueError(
            "timing must be finite with 0 < bin width <= period and a positive IRF FWHM"
        )
    bin_count = int(np.ceil(np.nextafter(period_ns / bin_width_ns, 0)))
    edges = np.r_[np.arange(bin_count) * bin_width_ns, period_ns]
    sigma_ns = fwhm_ns / (2 * np.sqrt(2 * np.log(2)))
    return edges, irf_center_ns % period_ns, sigma_ns


def simulate(
    events,
    short_fraction,
    tau1_ns,
    tau2_ns,
    channel,
    seed,
    background_fraction=BACKGROUND_FRACTION,
    *,
    period_ns=PERIOD_NS,
    bin_width_ns=BIN_WIDTH_NS,
    irf_center_ns=IRF_CENTER_NS,
    irf_fwhm_ns=None,
    chunk_events=500_000,
    short_counts=None,
):
    """Return bin centers and a uint32 histogram with shape (rows, cols, bins).

    ``events`` is a 2D array of nonnegative integers. Each pixel's histogram
    sums to this supplied total, including background. Lifetime and fraction
    arguments may be scalars or arrays broadcastable to the count map. Arrival
    times are sampled in continuous time, convolved with Gaussian jitter and
    folded into one laser period before binning. The same seed and settings
    reproduce the counts. If short_counts is given, the component assignments
    have already been drawn. Only arrival times and the response are sampled.
    """
    edges, center_ns, sigma_ns = _timing(
        channel, period_ns, bin_width_ns, irf_center_ns, irf_fwhm_ns
    )
    counts = np.asarray(events, dtype=float)
    if (
        counts.ndim != 2
        or counts.size == 0
        or not np.isfinite(counts).all()
        or np.any(counts < 0)
        or np.any(counts > np.iinfo(np.uint32).max)
        or np.any(counts != np.floor(counts))
    ):
        raise ValueError("events must be a nonempty 2D array of nonnegative uint32-range integers")
    if not 0 <= background_fraction <= 1:
        raise ValueError("background_fraction must be in [0, 1]")
    if not isinstance(chunk_events, (int, np.integer)) or chunk_events < 1:
        raise ValueError("chunk_events must be a positive integer")

    fraction, short, long = [
        np.broadcast_to(np.asarray(value, dtype=float), counts.shape).ravel()
        for value in (short_fraction, tau1_ns, tau2_ns)
    ]
    if (
        not np.isfinite([fraction, short, long]).all()
        or np.any(fraction < 0)
        or np.any(fraction > 1)
        or np.any(short <= 0)
        or np.any(long <= short)
    ):
        raise ValueError(
            "parameters must satisfy 0 <= short_fraction <= 1 and 0 < tau1_ns < tau2_ns"
        )
    photon_short = fraction * short / (fraction * short + (1 - fraction) * long)
    if short_counts is not None:
        supplied = np.asarray(short_counts, dtype=float)
        if (supplied.shape != counts.shape or not np.isfinite(supplied).all()
                or (supplied < 0).any() or (supplied > counts).any()
                or (supplied != np.floor(supplied)).any() or background_fraction):
            raise ValueError("Require valid short counts and zero timing background")
        short_counts = supplied.ravel().astype(np.int64)
    event_end = np.cumsum(counts.ravel(), dtype=np.int64)
    bin_count = edges.size - 1
    histogram = np.zeros((counts.size, bin_count), dtype=np.uint32)
    rng = np.random.default_rng(seed)

    for start in range(0, event_end[-1], chunk_events):
        stop = min(start + chunk_events, event_end[-1])
        pixels = np.searchsorted(event_end, np.arange(start, stop), side="right")
        if short_counts is None:
            choose_short = rng.random(pixels.size) < photon_short[pixels]
        else:
            # Allocate the last short_counts photons of each pixel, even when
            # its events span chunks. Within-pixel order is irrelevant.
            choose_short = event_end[pixels] - np.arange(start, stop) <= short_counts[pixels]
        lifetimes = np.where(choose_short, short[pixels], long[pixels])
        arrivals = rng.exponential(lifetimes) + rng.normal(center_ns, sigma_ns, pixels.size)
        if background_fraction:
            ambient = rng.random(pixels.size) < background_fraction
            arrivals[ambient] = rng.uniform(0, period_ns, np.count_nonzero(ambient))
        bins = np.minimum(((arrivals % period_ns) / bin_width_ns).astype(np.int64), bin_count - 1)
        first, last = pixels[0], pixels[-1] + 1
        offsets = (pixels - first) * bin_count + bins
        tally = np.bincount(offsets, minlength=(last - first) * bin_count).reshape(-1, bin_count)
        histogram[first:last] += tally.astype(np.uint32)

    return (edges[1:] + edges[:-1]) / 2, histogram.reshape(*counts.shape, bin_count)


def _component_bins(edges, center_ns, sigma_ns, tau_ns):
    """Integrate a Gaussian-convolved exponential over the periodic bins."""
    period_ns = edges[-1]
    # Extend to where the Gaussian and exponential tails have negligible mass.
    first_copy = int(np.floor((center_ns - 9 * sigma_ns) / period_ns))
    last_copy = int(np.floor((center_ns + 9 * sigma_ns + 36 * tau_ns) / period_ns))
    copies = np.arange(first_copy, last_copy + 1)[:, np.newaxis]
    standardized = (edges + copies * period_ns - center_ns) / sigma_ns
    ratio = sigma_ns / tau_ns
    exponential_term = np.exp(ratio * (0.5 * ratio - standardized) + log_ndtr(standardized - ratio))
    # Difference the two ex-Gaussian CDF terms separately to preserve late bins.
    mass = (np.diff(ndtr(standardized)) - np.diff(exponential_term)).sum(axis=0)
    mass = np.maximum(mass, 0)
    return mass / mass.sum()


@dataclass(frozen=True)
class FitResult:
    short_fraction: float
    tau1_ns: float
    tau2_ns: float
    tau_amp_ns: float
    tau_int_ns: float
    events: int
    converged: bool
    at_bound: bool


def fit(
    histogram,
    channel,
    *,
    background_fraction=BACKGROUND_FRACTION,
    period_ns=PERIOD_NS,
    bin_width_ns=BIN_WIDTH_NS,
    irf_center_ns=IRF_CENTER_NS,
    irf_fwhm_ns=None,
    fixed_lifetimes_ns=None,
):
    """Fit one 1D homogeneous decay by a conditional multinomial likelihood.

    The known timing and background fraction must describe the supplied data.
    The free fit searches short lifetimes in [0.001, 3] ns and lifetime gaps in
    [0.020, 12] ns. With ``fixed_lifetimes_ns=(short, long)``, only mixture
    weight is estimated. Near-bound solutions are flagged separately from
    optimizer convergence. Convergence alone is no evidence of identifiability.
    """
    edges, center_ns, sigma_ns = _timing(
        channel, period_ns, bin_width_ns, irf_center_ns, irf_fwhm_ns
    )
    counts = np.asarray(histogram, dtype=float)
    if (
        counts.shape != (edges.size - 1,)
        or not np.isfinite(counts).all()
        or np.any(counts < 0)
        or np.any(counts != np.floor(counts))
        or counts.sum() <= 0
    ):
        raise ValueError("fit requires a nonempty pooled 1D integer histogram matching the timing")
    if not 0 <= background_fraction < 1:
        raise ValueError("fit requires background_fraction in [0, 1)")
    if counts.size < (4 if fixed_lifetimes_ns is None else 2):
        raise ValueError("too few time bins for the number of fitted parameters")

    observed = counts > 0
    frequencies = counts[observed] / counts.sum()
    background = background_fraction * np.diff(edges)[observed] / period_ns
    tiny = np.finfo(float).tiny

    def component(tau_ns):
        return (1 - background_fraction) * _component_bins(edges, center_ns, sigma_ns, tau_ns)[
            observed
        ]

    def loss(weight, short, long):
        probability = background + long + weight * (short - long)
        return -frequencies @ np.log(np.maximum(probability, tiny))

    if fixed_lifetimes_ns is None:

        def objective(parameters):
            weight, short_ns, gap_ns = parameters
            return loss(weight, component(short_ns), component(short_ns + gap_ns))

        fits = [
            minimize(
                objective,
                start,
                method="L-BFGS-B",
                bounds=_FIT_BOUNDS,
                options={"ftol": 2e-12, "gtol": 1e-6},
            )
            for start in ((0.4, 0.45, 2.5), (0.2, 0.18, 1.5), (0.65, 0.80, 4.0))
        ]
        best = min(fits, key=lambda result: result.fun)
        photon_short, tau1_ns, gap_ns = best.x
        tau2_ns = tau1_ns + gap_ns
        at_bound = any(
            min(value - lower, upper - value) < 1e-3
            for value, (lower, upper) in zip(best.x, _FIT_BOUNDS)
        )
    else:
        tau1_ns, tau2_ns = fixed_lifetimes_ns
        if not np.isfinite([tau1_ns, tau2_ns]).all() or not 0 < tau1_ns < tau2_ns:
            raise ValueError("fixed lifetimes must be finite with 0 < tau1_ns < tau2_ns")
        short, long = component(tau1_ns), component(tau2_ns)
        best = minimize_scalar(
            loss, bounds=(0, 1), args=(short, long), method="bounded", options={"xatol": 1e-9}
        )
        photon_short = best.x
        at_bound = min(photon_short, 1 - photon_short) < 1e-3

    short_amplitude = photon_short / tau1_ns
    long_amplitude = (1 - photon_short) / tau2_ns
    short_fraction = short_amplitude / (short_amplitude + long_amplitude)
    return FitResult(
        float(short_fraction),
        float(tau1_ns),
        float(tau2_ns),
        float(short_fraction * tau1_ns + (1 - short_fraction) * tau2_ns),
        float(photon_short * tau1_ns + (1 - photon_short) * tau2_ns),
        int(counts.sum()),
        bool(best.success),
        bool(at_bound),
    )


def validate(event_budgets, replicates=24, seed=20261208):
    """Quantify synthetic fit errors versus total events in one pooled decay."""
    budgets = tuple(event_budgets)
    if (
        not budgets
        or any(not isinstance(count, (int, np.integer)) or count < 1 for count in budgets)
        or not isinstance(replicates, (int, np.integer))
        or replicates < 1
    ):
        raise ValueError("positive integer event budgets and replicate count are required")
    rng = np.random.default_rng(seed)
    results = []
    for channel, (amplitude, tau1_ns, tau2_ns) in _VALIDATION_TRUTH.items():
        truth = {
            "short_fraction": amplitude,
            "tau1_ns": tau1_ns,
            "tau2_ns": tau2_ns,
            "tau_amp_ns": amplitude * tau1_ns + (1 - amplitude) * tau2_ns,
        }
        truth["tau_int_ns"] = (amplitude * tau1_ns**2 + (1 - amplitude) * tau2_ns**2) / truth[
            "tau_amp_ns"
        ]
        for budget in budgets:
            base, remainder = divmod(budget, 4)
            events = (base + (np.arange(4) < remainder)).reshape(2, 2)
            fits = {"free_lifetimes": [], "known_lifetimes": []}
            for _ in range(replicates):
                _, histogram = simulate(
                    events, amplitude, tau1_ns, tau2_ns, channel, int(rng.integers(2**63))
                )
                pooled = histogram.sum(axis=(0, 1))
                fits["free_lifetimes"].append(fit(pooled, channel))
                fits["known_lifetimes"].append(
                    fit(pooled, channel, fixed_lifetimes_ns=(tau1_ns, tau2_ns))
                )

            for mode, fitted in fits.items():
                errors = {}
                for parameter, value in truth.items():
                    delta = np.asarray([getattr(result, parameter) - value for result in fitted])
                    errors[parameter] = {
                        "mean_bias": float(delta.mean()),
                        "mean_absolute_error": float(np.abs(delta).mean()),
                        "p90_absolute_error": float(np.quantile(np.abs(delta), 0.90)),
                    }
                results.append(
                    {
                        "channel": channel,
                        "events": int(budget),
                        "fit": mode,
                        "replicates": int(replicates),
                        "converged": sum(result.converged for result in fitted),
                        "at_bound": sum(result.at_bound for result in fitted),
                        "truth": truth,
                        "errors": errors,
                    }
                )

    return {
        "seed": seed,
        "period_ns": PERIOD_NS,
        "bin_width_ns": BIN_WIDTH_NS,
        "irf_center_ns": IRF_CENTER_NS,
        "irf_gaussian_fwhm_ns": IRF_FWHM_NS,
        "background_fraction": BACKGROUND_FRACTION,
        "scope": "Synthetic homogeneous pooled decays with known timing and background fraction. "
        "Known-lifetime fits are supplied the true components. Errors include every fit.",
        "results": results,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    validation = commands.add_parser(
        "validate", help="simulate and independently fit pooled count sweeps"
    )
    validation.add_argument("--counts", nargs="+", type=int, default=[70, 200, 700, 2000, 10_000])
    validation.add_argument("--replicates", type=int, default=24)
    validation.add_argument("--seed", type=int, default=20261208)
    validation.add_argument("--output", type=Path)
    options = parser.parse_args()
    result = validate(options.counts, options.replicates, options.seed)
    encoded = json.dumps(result, indent=2, allow_nan=False) + "\n"
    if options.output is None:
        print(encoded, end="")
    else:
        with options.output.open("x", encoding="utf-8") as out:
            out.write(encoded)


if __name__ == "__main__":
    main()
