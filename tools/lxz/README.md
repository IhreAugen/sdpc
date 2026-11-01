# Exact LXZ input preparation and verified SDPX solves

> Current status (2026-11-01): see [the snapshot notes](../../CURRENT_SNAPSHOT.md). The dated October 31 results below are historical; the latest default Float64 17759/test2 runs both fail their original-coordinate gates.

This adapter reads the rational `LXZSDP 1` models from the LXZ project. It
preserves the problem

$$
\min_w c_0+c^T w,\qquad F_b(w)=F_{b0}+\sum_jw_jF_{bj}\succeq0,
\qquad Ew+e=0.
$$

It does not execute archived Python/Mathematica scripts, deserialize pickle,
read archived solutions, replace the Rust solver, or lower its precision.
The exact parser, coordinate reduction and rational certifier were adapted
from LXZ; their source hashes are recorded in `LXZ_SOURCE.json`.

## Run

Requires Python 3 with mpmath, a C++20 compiler and GMP headers/libraries.
The helpers were tested on macOS arm64 with Homebrew GMP. They do not need
MPFR or Accelerate; the native SDPX executable supplies those numerical
capabilities. Build SDPX separately using the repository's normal feature
set, or use a matching frozen binary from the reproduction package.

```sh
python3 tools/lxz/build.py
python3 tools/lxz/lxz.py run MODEL.lxz NEW_OUTPUT_DIRECTORY \
  --binary /absolute/path/to/sdpx --bits 1024 --tolerance 1e-100 --threads 4
```

For Float64 use `--bits 53 --tolerance 1e-7`. `--bits auto` selects a compiled
MPFR width **before** the main solve, approximately twice the target accuracy
bits plus 128 guard bits. This is a starting policy, not a condition-number
guarantee. An explicit width is respected. There is no precision ladder or
low-precision warm start. Auxiliary 256-bit center searches propose faces;
only exact rational identities authorize a reduction. Their points are
never used to initialize the main solve.

Each output directory must be new. Native time limits are checked at
iteration boundaries; an external watchdog preserves an incomplete result
or records termination. `AlmostSolved` and failed audits are never promoted.
The workflow can still fail on ill-conditioned or unsupported problems.

## Reuse a verified preparation

Preparation is independent of arithmetic precision and extremum direction.
It can be reused for upper/lower solves at the **same rational input**.

```sh
python3 tools/lxz/lxz.py prepare MODEL.lxz NEW_BASIC_DIRECTORY
python3 tools/lxz/facial.py NEW_BASIC_DIRECTORY NEW_FACE_DIRECTORY \
  --binary /absolute/path/to/sdpx --bits 256 --threads 4
# face-summary.json reports final_prepared and whether an exact positive
# center was found. An unresolved search makes no infeasibility claim.
python3 tools/lxz/lxz.py solve FINAL_PREPARED_DIRECTORY NEW_SOLVE_DIRECTORY \
  --binary /absolute/path/to/sdpx --bits 1024 --tolerance 1e-100 --bound upper
```

Every model, reconstruction and proof is explicit. `solve` hashes them again,
including each parent of a facial-reduction chain. To disable reuse, prepare
the original model into a new directory. Changing lambda or h requires a
new model and new preparation. `prepare --order original` disables the
frequency-based variable permutation for comparisons.

The original restricted LXZ text format can be imported without executing
its accompanying scripts:

```sh
python3 tools/lxz/lxz.py import RAW_TEXT_DIRECTORY NEW_MODEL.lxz --lambda 1 --h 0.05
```

## Mathematical transformations

1. A variable permutation prioritizes the objective and frequently used
   matrix coefficients. It changes the Gaussian-elimination order, with an
   explicit inverse permutation. Every original coefficient and the objective
   constant are verified independently.
2. Rational elimination produces `w=p+Tz`. A PSD zero diagonal forces its row
   and column to vanish; those equations are inserted before coordinates are
   removed. No floating rank or feasibility tolerance deletes a constraint.
3. A proposed common row space is accepted only after checking **all affine
   coefficient identities**. Its lift satisfies `F=A H A^T`, `A[I,:]=I`, so
   `F >= 0` is equivalent to the selected principal block `H >= 0`. Failed
   identities add actual coefficient rows, increasing the exact rank.
4. Additional faces use positive rational weights and vectors satisfying

   $$\sum_t a_t u_t^T F_{b_t}(z)u_t\equiv0,\qquad a_t>0.$$

   For feasible PSD matrices each summand is nonnegative. Thus every term
   vanishes, and the PSD Gram representation implies `F_b u=0`. These linear
   equations preserve the entire feasible set. C++/GMP and an independent
   Python/Fraction implementation check the complete identity and every
   appended equation. Original coordinate directions are transported through
   exact lifts and searched first. Numerical auxiliary matrices only propose
   rational directions when this search is insufficient.

The automatic search supports zero/opposite quadratic forms in its proposed
directions. It is not a complete general facial-reduction algorithm.

## Main solve and independent acceptance

The final conic input uses upper-triangle `svec`, with off-diagonals multiplied
by `sqrt(2)`. Rationals and this factor are serialized with 40 decimal guard
digits beyond the requested precision. The objective constant is retained
in reporting and certification; `upper` changes only the objective sign.

The native HSD engine is unchanged except for fixed-tau corrector feasibility:

$$P\Delta x+A^T\Delta z=-r_d,\qquad A\Delta x+\Delta s=-r_p.$$

Only this phase uses the full linear residual; its complementarity equation
is unchanged. Outside the phase the original `(1-sigma)` forcing remains.
At a step alpha, exact linear feasibility now falls by `1-alpha`, rather
than `1-alpha*(1-sigma)`. The adapter sets the existing MPFR centering floor
to 0.1 so feasibility can decay faster than complementarity. No global
centering default, stopping gate or regularization tolerance is weakened.

`audit.py` uses Fraction reconstruction and higher-precision mpmath arithmetic
for primal/dual equations, the gap and cone spectra. Original PSD error is
bounded through the already verified congruence lifts. This is numerical
evidence. The final MPFR gate additionally requires:

- a rational primal point and exactly corrected dual stationarity;
- exact positive definiteness using integer Bareiss elimination;
- an independent Fraction/Schur-complement check and an outward-rounded
  optimal-value interval narrower than the requested tolerance.

The resulting interval certifies the original **rational model** through
the verified transformation chain. It does not assert that the original
degenerate SDP has attained standard-form dual multipliers. It also does
not independently validate the physics that generated the input model.

`--full-original-audit` directly recomputes all matrices of the final
preparation's source model; for a multi-face chain, the earlier stages are
justified by their full exact coefficient proofs and nested reconstruction.

## Tests and present limits

```sh
python3 tools/lxz/test_lxz.py --binary /absolute/path/to/sdpx \
  --work-dir NEW_TEST_DIRECTORY
```

Tests cover both objective signs and a nonzero constant, exact comparison
with `3 +/- sqrt(2)`, missed proposal directions, false exposing identities,
corrupted lifts/caches, and a non-coordinate face with nested reconstruction.

The October 31, 2026 run certified the lower problems of the 2593- and
5007-variable lambda=1 data at `1e-100`. A separate 1024-bit 2593 solve at
`1e-112` obtained an independently certified interval of width
`4.495619587558e-115`. The 17759-variable Float64 case still
returned `NumericalError`; its bounded MPFR center probe was incomplete.
`test2` reached its Float64 time limit. The largest inputs were inventoried
and reduced experimentally but not fully solved/audited. Constant reduced
models and a complete infeasible/unbounded/weakly-infeasible classification
are not implemented by this adapter. No universal speed or success guarantee
is asserted. Consult the bundled raw records before making performance claims.
