#!/usr/bin/env python3
"""Worst-case, RSS and Monte Carlo tolerancing for 1D assemblies.

For a stack of dimensions that closes a gap or clearance, this reports the
nominal, the arithmetic worst case, the statistical (RSS) band, and a Monte
Carlo distribution with the predicted yield against the drawing limits.

Standard library only -- no numpy, so it runs anywhere Python 3 does.

    python3 stackup.py assembly.json
    python3 stackup.py assembly.json --json --samples 200000
    python3 stackup.py --demo
"""
from __future__ import annotations

import argparse
import json
import math
import random
import sys

DISTRIBUTIONS = ("normal", "uniform")


def load_spec(path):
    with open(path) as fh:
        return json.load(fh)


def validate(spec):
    dims = spec.get("dimensions")
    if not dims:
        raise ValueError("spec has no dimensions")
    for d in dims:
        for field in ("nominal", "tol_plus", "tol_minus"):
            if field not in d:
                raise ValueError("dimension %r is missing %r" % (d.get("name", "?"), field))
        if d["tol_plus"] < 0 or d["tol_minus"] < 0:
            raise ValueError("dimension %r has a negative tolerance" % d.get("name", "?"))
        if d.get("sign", 1) not in (1, -1):
            raise ValueError("dimension %r: sign must be +1 or -1" % d.get("name", "?"))
        if d.get("distribution", "normal") not in DISTRIBUTIONS:
            raise ValueError("dimension %r: distribution must be one of %s"
                             % (d.get("name", "?"), ", ".join(DISTRIBUTIONS)))
    return dims


def nominal(dims):
    return sum(d.get("sign", 1) * d["nominal"] for d in dims)


def worst_case(spec):
    """Arithmetic sum of every tolerance: the guaranteed envelope."""
    dims = validate(spec)
    lo = nominal(dims) - sum(d["tol_minus"] for d in dims)
    hi = nominal(dims) + sum(d["tol_plus"] for d in dims)
    return lo, hi


def rss(spec, k=3.0, shift=1.0):
    """Statistical limits. Each tolerance is treated as +/-k sigma, then the
    variances add in quadrature. `shift` inflates the band for a process whose
    mean wanders from nominal (1.5 is the usual automotive/medical guard)."""
    dims = validate(spec)
    variance = 0.0
    for d in dims:
        half_width = (d["tol_plus"] + d["tol_minus"]) / 2.0
        sigma = half_width / k
        variance += sigma * sigma
    sigma_total = math.sqrt(variance)
    band = k * sigma_total * shift
    return nominal(dims) - band, nominal(dims) + band, sigma_total


def _draw(dim, rng):
    sign = dim.get("sign", 1)
    if dim.get("distribution", "normal") == "uniform":
        half = (dim["tol_plus"] + dim["tol_minus"]) / 2.0
        return sign * rng.uniform(dim["nominal"] - half, dim["nominal"] + half)
    sigma = ((dim["tol_plus"] + dim["tol_minus"]) / 2.0) / 3.0
    return sign * rng.gauss(dim["nominal"], sigma or 1e-12)


def monte_carlo(spec, samples=100000, seed=12345):
    dims = validate(spec)
    rng = random.Random(seed)
    gaps = []
    for _ in range(samples):
        gaps.append(sum(_draw(d, rng) for d in dims))
    gaps.sort()
    mean = sum(gaps) / len(gaps)
    variance = sum((g - mean) ** 2 for g in gaps) / (len(gaps) - 1)
    return {
        "samples": samples,
        "seed": seed,
        "mean": mean,
        "sigma": math.sqrt(variance),
        "min": gaps[0],
        "max": gaps[-1],
        "p0_135": gaps[int(0.00135 * samples)],
        "p2_5": gaps[int(0.025 * samples)],
        "p50": gaps[len(gaps) // 2],
        "p97_5": gaps[int(0.975 * samples)],
        "p99_865": gaps[int(0.99865 * samples)],
    }


def yield_against(spec, mc, samples=100000):
    """Fraction inside the drawing limits, from the same seeded Monte Carlo run."""
    dims = validate(spec)
    limits = spec.get("limit")
    if not limits:
        return None
    rng = random.Random(mc["seed"])
    inside = 0
    for _ in range(samples):
        gap = sum(_draw(d, rng) for d in dims)
        low_ok = gap >= limits.get("min", -math.inf)
        high_ok = gap <= limits.get("max", math.inf)
        if low_ok and high_ok:
            inside += 1
    return inside / samples


def _within(value_lo, value_hi, limit_lo, limit_hi, eps=1e-9):
    """Limits sit exactly on a tolerance boundary all the time; don't let binary
    floating point turn a design that just meets the drawing into a failure."""
    return value_lo >= limit_lo - eps and value_hi <= limit_hi + eps


def analyze(spec, samples=100000, seed=12345, k=3.0, shift=1.0):
    dims = validate(spec)
    wc_lo, wc_hi = worst_case(spec)
    rss_lo, rss_hi, sigma = rss(spec, k, shift)
    mc = monte_carlo(spec, samples, seed)
    limits = spec.get("limit")
    result = {
        "name": spec.get("name", ""),
        "dimensions": len(dims),
        "nominal": nominal(dims),
        "worst_case": {"min": wc_lo, "max": wc_hi, "total_tolerance": sum(
            d["tol_plus"] + d["tol_minus"] for d in dims) / 2.0},
        "rss": {"min": rss_lo, "max": rss_hi, "sigma": sigma, "k": k, "shift": shift},
        "monte_carlo": mc,
        "yield": yield_against(spec, mc, samples) if limits else None,
        "limits": limits,
    }
    if limits:
        lo = limits.get("min", -math.inf)
        hi = limits.get("max", math.inf)
        result["verdict"] = {
            "worst_case_passes": _within(wc_lo, wc_hi, lo, hi),
            "rss_passes": _within(rss_lo, rss_hi, lo, hi),
            "expected_parts_out_of_spec_per_million": round(
                (1.0 - result["yield"]) * 1e6, 1),
        }
    return result


def render_text(result):
    out = []
    if result["name"]:
        out.append("Stack-up: %s" % result["name"])
    out.append("nominal gap:            %+.4f" % result["nominal"])
    wc = result["worst_case"]
    out.append("worst case (arithmetic): %+.4f  to  %+.4f   (envelope %.4f)"
               % (wc["min"], wc["max"], wc["max"] - wc["min"]))
    r = result["rss"]
    out.append("RSS (k=%.1f, shift=%.2f):  %+.4f  to  %+.4f   (sigma %.4f)"
               % (r["k"], r["shift"], r["min"], r["max"], r["sigma"]))
    mc = result["monte_carlo"]
    out.append("Monte Carlo (%d draws):  mean %+.4f  sigma %.4f" %
               (mc["samples"], mc["mean"], mc["sigma"]))
    out.append("  0.135%% %+.4f | 2.5%% %+.4f | 50%% %+.4f | 97.5%% %+.4f | 99.865%% %+.4f"
               % (mc["p0_135"], mc["p2_5"], mc["p50"], mc["p97_5"], mc["p99_865"]))
    if result["limits"]:
        lim = result["limits"]
        out.append("limits: min %s  max %s"
                   % (lim.get("min", "-inf"), lim.get("max", "inf")))
        v = result["verdict"]
        out.append("worst case passes: %s" % ("yes" if v["worst_case_passes"] else "NO"))
        out.append("RSS passes:        %s" % ("yes" if v["rss_passes"] else "NO"))
        out.append("predicted yield:   %.4f%%  (%.1f parts per million out of spec)"
                   % (result["yield"] * 100.0, v["expected_parts_out_of_spec_per_million"]))
    return "\n".join(out)


def demo_spec():
    return {
        "name": "Bearing shoulder clearance",
        "unit": "mm",
        "limit": {"min": 0.00, "max": 0.30},
        "dimensions": [
            {"name": "housing bore depth", "nominal": 12.00, "tol_plus": 0.05,
             "tol_minus": 0.05, "sign": +1},
            {"name": "bearing width", "nominal": 7.00, "tol_plus": 0.02,
             "tol_minus": 0.02, "sign": -1},
            {"name": "shim thickness", "nominal": 4.85, "tol_plus": 0.03,
             "tol_minus": 0.03, "sign": -1},
        ],
    }


def demo_tight_spec():
    """Nine contributors of the same size -- arithmetic says scrap, statistics say ship."""
    dims = [{"name": "plate %d" % i, "nominal": 1.00, "tol_plus": 0.05,
             "tol_minus": 0.05, "sign": +1} for i in range(9)]
    dims.append({"name": "spacer", "nominal": 8.75, "tol_plus": 0.05,
                 "tol_minus": 0.05, "sign": -1})
    return {"name": "Nine-plate stack", "unit": "mm", "limit": {"min": 0.00}, "dimensions": dims}


def main(argv=None):
    ap = argparse.ArgumentParser(description="Tolerance stack-up: worst case, RSS, Monte Carlo.")
    ap.add_argument("spec", nargs="?", help="JSON assembly spec; omit when using --demo")
    ap.add_argument("--samples", type=int, default=100000, help="Monte Carlo draws")
    ap.add_argument("--seed", type=int, default=12345, help="RNG seed for reproducible runs")
    ap.add_argument("--k", type=float, default=3.0, help="sigma multiple each tolerance represents")
    ap.add_argument("--shift", type=float, default=1.0, help="mean-shift guard factor (try 1.5)")
    ap.add_argument("--demo", choices=["bearing", "tight"], default=None,
                    help="built-in example; 'tight' shows where RSS beats worst case")
    ap.add_argument("--json", action="store_true", help="machine-readable output")
    args = ap.parse_args(argv)

    if args.demo == "bearing":
        spec = demo_spec()
    elif args.demo == "tight":
        spec = demo_tight_spec()
    elif args.spec:
        spec = load_spec(args.spec)
    else:
        ap.error("give a JSON spec or --demo bearing|tight")

    result = analyze(spec, args.samples, args.seed, args.k, args.shift)
    if args.json:
        print(json.dumps(result, indent=2))
    else:
        print(render_text(result))
    return 0 if (not result["limits"] or result["verdict"]["rss_passes"]) else 1


if __name__ == "__main__":
    sys.exit(main())
