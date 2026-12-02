---
name: tolerance-stackup
description: Compute worst-case, RSS and Monte Carlo tolerance stack-ups for a 1D assembly and predict the yield against drawing limits. Use when checking whether a stack of toleranced dimensions closes a gap or clearance, deciding which contributor to tighten, or explaining why an arithmetic worst case is too pessimistic.
license: MIT
compatibility: Python 3.9+, no third-party dependencies
metadata:
  author: Aditya Shankar
  version: 1.0.0
---

# Tolerance stack-up

Given a stack of toleranced dimensions that closes a gap, report the nominal,
the arithmetic worst case, the statistical (RSS) band, a Monte Carlo
distribution and the predicted yield.

## Assembly spec format

```json
{
  "name": "Bearing shoulder clearance",
  "unit": "mm",
  "limit": {"min": 0.00, "max": 0.30},
  "dimensions": [
    {"name": "housing bore depth", "nominal": 12.00, "tol_plus": 0.05,
     "tol_minus": 0.05, "sign": +1}
  ]
}
```

- `sign` is +1 for a contributor and -1 for a subtractor.
- `tol_plus` / `tol_minus` are independent, so asymmetric tolerances work.
- `distribution` is `normal` (default) or `uniform`.
- `limit` is optional; without it the tool reports the bands and skips the
  verdict.

## Workflow

1. Run it:

   ```
   python3 scripts/stackup.py assembly.json
   ```

   Add `--samples` for a tighter Monte Carlo, `--seed` to reproduce a run
   exactly, and `--shift 1.5` to keep the usual mean-shift guard for a process
   whose mean wanders off nominal.
2. **Compare worst case and RSS before you change anything.** A stack that
   fails worst case and passes RSS is the normal case, not a broken model -- it
   means no assembly will actually sit at the arithmetic extreme. Nine equal
   contributors is the classic demonstration: `--demo tight`.
3. When a stack fails both, tighten the largest contributor. Because variances
   add in quadrature, a contributor twice as wide as the next contributes four
   times the variance. Halving the widest tolerance is almost always the
   cheapest fix.
4. Quote the yield, not just pass/fail. "Worst case fails, predicted yield
   99.99%" is a real engineering position; "worst case fails" alone is not.

## Rules

- Never mix units. If the spec is in mm, every `nominal` is in mm.
- Worst case is a hard envelope and is the right answer only when a single
  out-of-spec assembly is unacceptable (safety-critical, one-off, a clearance
  that must never close). For volume production, RSS plus Monte Carlo is the
  honest model.
- RSS assumes independent, centered processes. If two contributors come from
  the same machine or the same lot, they are correlated and RSS understates the
  spread. Say so rather than reporting the optimistic number.
- The normal distribution assigns nonzero probability to physically impossible
  values. For a contributor with a hard manufacturing limit, use `uniform`.

## Verification

`python3 -m unittest discover -s tests -v` -- checks the analytic worst case
and RSS against hand calculations, confirms Monte Carlo recovers the predicted
sigma, and exercises the boundary where worst case fails but RSS passes.
