#!/usr/bin/env python3
"""Low-precision SU(2) Clifford+T lattice candidate search.

This is a practical prototype for the paper's 8-dimensional integer search:

    u_j = (a_j + b_j zeta + c_j zeta^2 + d_j zeta^3) / sqrt(2)^k.

It uses exact Z[sqrt(2)] norm filtering and floating-point target-distance
checks. It is meant for small-to-moderate k experiments, not as a replacement
for a production fixed-dimension integer-point enumerator.

Common angle-synthesis use:

    python3 scripts/su2_lattice_search.py --angle 0.37 --epsilon 1e-7 --k-min 0 --k-max 20

For Rz(theta), --angle and --rz are equivalent.  The optional
--rz-unit-only mode searches the conservative diagonal subfamily u2 = 0.
"""

from __future__ import annotations

import argparse
import itertools
import math
from dataclasses import dataclass
from typing import Iterator, Sequence


Coeff4 = tuple[int, int, int, int]
Target = tuple[complex, complex]
NormPair = tuple[int, int]

ZETA = complex(math.sqrt(0.5), math.sqrt(0.5))


@dataclass(frozen=True)
class Candidate:
    """A candidate pair (u1, u2) represented by two Z[zeta] coefficient tuples."""

    coeffs1: Coeff4
    coeffs2: Coeff4
    k: int

    @property
    def u1(self) -> complex:
        return coeffs_to_complex(self.coeffs1, self.k)

    @property
    def u2(self) -> complex:
        return coeffs_to_complex(self.coeffs2, self.k)

    @property
    def distance_to_identity(self) -> float:
        return diamond_distance_su2(self.u1, self.u2, *target_identity())


def coeffs_to_complex(coeffs: Sequence[int], k: int) -> complex:
    """Decode a + b*zeta + c*zeta^2 + d*zeta^3 divided by sqrt(2)^k."""

    a, b, c, d = coeffs
    numerator = a + b * ZETA + c * 1j + d * (ZETA**3)
    return numerator / (math.sqrt(2.0) ** k)


def norm_pair(coeffs: Sequence[int]) -> NormPair:
    """Return (p, q) for |a+bz+c z^2+d z^3|^2 = p + q*sqrt(2)."""

    a, b, c, d = coeffs

    # Expanding with zeta=(1+i)/sqrt(2):
    #
    #   |a + b*zeta + c*i + d*zeta^3|^2
    #     = (a^2+b^2+c^2+d^2)
    #       + (a(b-d)+c(b+d))*sqrt(2).
    #
    # Keeping this as the integer pair (p, q) avoids fragile floating-point
    # equality checks for the exact normalization equation.
    p = a * a + b * b + c * c + d * d
    q = a * (b - d) + c * (b + d)
    return p, q


def target_identity() -> Target:
    """The identity target in SU(2) coordinates (v1, v2)."""

    return 1.0 + 0.0j, 0.0 + 0.0j


def target_rz(theta: float) -> Target:
    """Return SU(2) coordinates for an arbitrary Rz(theta), up to global phase.

    Rz(theta) = diag(e^{-i theta/2}, e^{i theta/2}). In the paper's SU(2)
    coordinates this means v1 = e^{-i theta/2}, v2 = 0.
    """

    return complex(math.cos(theta / 2.0), -math.sin(theta / 2.0)), 0.0 + 0.0j


def diamond_distance_su2(u1: complex, u2: complex, v1: complex, v2: complex) -> float:
    """Diamond distance between SU(2)-form unitaries parameterized by pairs."""

    # For U=(u1,u2) and V=(v1,v2), Proposition 2.1 in the paper reduces the
    # single-qubit unitary channel distance to the real inner product on S^3:
    #
    #   d(U,V) = sqrt(1 - |Re(u1*conj(v1)+u2*conj(v2))|^2).
    score = abs((u1 * v1.conjugate() + u2 * v2.conjugate()).real)
    score = min(1.0, max(0.0, score))
    return math.sqrt(max(0.0, 1.0 - score * score))


def coefficient_bound_for_k(k: int, scale: float = 1.5) -> int:
    """A conservative coefficient box bound for low-k exploration."""

    # Since the numerator has size about sqrt(2)^k, coefficients usually live
    # around that scale.  The factor is deliberately conservative for a simple
    # prototype; a true convex-body enumerator would use tighter inequalities.
    return max(1, math.ceil(scale * (math.sqrt(2.0) ** k)))


def all_coeffs(bound: int) -> Iterator[Coeff4]:
    values = range(-bound, bound + 1)
    yield from itertools.product(values, repeat=4)


def enumerate_lattice_candidates(
    target: Target,
    epsilon: float,
    k: int,
    coeff_bound: int | None = None,
    max_results: int | None = None,
    norm_tolerance: float = 1e-12,
) -> Iterator[Candidate]:
    """Enumerate normalized candidates close to target.

    The normalization |u1|^2 + |u2|^2 = 1 is checked exactly in Z[sqrt(2)]:
    if |num_j|^2 = p_j + q_j sqrt(2), then the sum must equal 2^k.
    """

    if not (0.0 < epsilon <= 1.0):
        raise ValueError("epsilon must be in (0, 1]")
    if k < 0:
        raise ValueError("k must be non-negative")

    v1, v2 = target
    bound = coeff_bound if coeff_bound is not None else coefficient_bound_for_k(k)
    target_p = 2**k
    threshold = math.sqrt(max(0.0, 1.0 - epsilon * epsilon))

    # Bucket coefficients by their exact algebraic norm.  If
    #
    #   |a + b*zeta + c*zeta^2 + d*zeta^3|^2 = p + q*sqrt(2),
    #
    # then normalized candidates satisfy
    #
    #   (p1 + p2) + (q1 + q2)*sqrt(2) = 2^k.
    #
    # This lets us avoid a full nested 8-dimensional loop: after enumerating
    # possible u1 numerators, u2 is found by an exact norm-complement lookup.
    coeffs_by_norm: dict[NormPair, list[Coeff4]] = {}
    for coeffs in all_coeffs(bound):
        p, q = norm_pair(coeffs)
        if q == 0 and p <= target_p:
            coeffs_by_norm.setdefault((p, q), []).append(coeffs)
        elif _norm_pair_to_float((p, q), k) <= 1.0 + norm_tolerance:
            coeffs_by_norm.setdefault((p, q), []).append(coeffs)

    emitted = 0
    for coeffs1, norm1 in ((c, norm_pair(c)) for bucket in coeffs_by_norm.values() for c in bucket):
        need = (target_p - norm1[0], -norm1[1])
        for coeffs2 in coeffs_by_norm.get(need, ()):
            candidate = Candidate(coeffs1, coeffs2, k)
            score = abs((candidate.u1 * v1.conjugate() + candidate.u2 * v2.conjugate()).real)
            if score <= threshold:
                continue
            yield candidate
            emitted += 1
            if max_results is not None and emitted >= max_results:
                return


def search_rz_unit_candidates(
    theta: float,
    epsilon: float,
    k: int,
    coeff_bound: int | None = None,
    max_results: int | None = None,
) -> Iterator[Candidate]:
    """Search diagonal/unit-circle candidates for an arbitrary Rz(theta).

    This is a faster special case for angle synthesis experiments.  It searches
    candidates with u2 = 0 and |u1| = 1 exactly, so only one Z[zeta] numerator
    is enumerated:

        u1 = (a + b*zeta + c*zeta^2 + d*zeta^3) / sqrt(2)^k.

    The exact unit-circle condition is

        |numerator|^2 = 2^k,

    which in Z[sqrt(2)] means norm_pair(coeffs) == (2^k, 0).  The final
    acceptance test is still the diamond-distance test against Rz(theta).

    This path is intentionally conservative: it may miss valid non-diagonal
    Clifford+T approximants, but it is useful for low-precision arbitrary-angle
    sweeps before plugging in a full convex-body integer enumerator.
    """

    if not (0.0 < epsilon <= 1.0):
        raise ValueError("epsilon must be in (0, 1]")
    if k < 0:
        raise ValueError("k must be non-negative")

    target = target_rz(theta)
    bound = coeff_bound if coeff_bound is not None else coefficient_bound_for_k(k)
    required_norm = (2**k, 0)

    emitted = 0
    zero = (0, 0, 0, 0)
    for coeffs in all_coeffs(bound):
        if norm_pair(coeffs) != required_norm:
            continue
        candidate = Candidate(coeffs, zero, k)
        if diamond_distance_su2(candidate.u1, candidate.u2, *target) >= epsilon:
            continue
        yield candidate
        emitted += 1
        if max_results is not None and emitted >= max_results:
            return


def search_k_range(
    target: Target,
    epsilon: float,
    k_min: int,
    k_max: int,
    coeff_bound: int | None = None,
    max_results: int | None = None,
) -> Iterator[Candidate]:
    """Search increasing k values and stop at the first nonempty layer."""

    if k_min < 0 or k_max < k_min:
        raise ValueError("expected 0 <= k_min <= k_max")

    for k in range(k_min, k_max + 1):
        layer = list(
            enumerate_lattice_candidates(
                target,
                epsilon=epsilon,
                k=k,
                coeff_bound=coeff_bound,
                max_results=max_results,
            )
        )
        if layer:
            yield from layer
            return


def _norm_pair_to_float(pair: NormPair, k: int) -> float:
    p, q = pair
    return (p + q * math.sqrt(2.0)) / (2**k)


def parse_complex_pair(values: Sequence[str]) -> Target:
    if len(values) != 2:
        raise argparse.ArgumentTypeError("expected two complex values: v1 v2")
    return complex(values[0]), complex(values[1])


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    target_group = parser.add_mutually_exclusive_group()
    target_group.add_argument("--rz", type=float, metavar="THETA", help="search for Rz(theta), theta in radians")
    target_group.add_argument("--angle", type=float, metavar="THETA", help="alias for --rz")
    target_group.add_argument("--identity", action="store_true", help="search for the identity target")
    parser.add_argument("--target", nargs=2, metavar=("V1", "V2"), help="custom SU(2) target coordinates")
    parser.add_argument("--epsilon", type=float, default=1e-7)
    parser.add_argument("--k", type=int, default=None, help="single denominator exponent to search")
    parser.add_argument("--k-min", type=int, default=0, help="first denominator exponent for range search")
    parser.add_argument("--k-max", type=int, default=8, help="last denominator exponent for range search")
    parser.add_argument("--bound", type=int, default=None)
    parser.add_argument("--max-results", type=int, default=20)
    parser.add_argument(
        "--rz-unit-only",
        action="store_true",
        help="for --rz/--angle, search only u2=0 unit-circle candidates",
    )
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    theta = args.rz if args.rz is not None else args.angle
    if args.target:
        target = parse_complex_pair(args.target)
    elif theta is not None:
        target = target_rz(theta)
    else:
        target = target_identity()

    if args.rz_unit_only and theta is None:
        raise SystemExit("--rz-unit-only requires --rz or --angle")

    if args.rz_unit_only:
        if args.k is None:
            candidates = _search_rz_unit_k_range(
                theta=theta,
                epsilon=args.epsilon,
                k_min=args.k_min,
                k_max=args.k_max,
                coeff_bound=args.bound,
                max_results=args.max_results,
            )
        else:
            candidates = search_rz_unit_candidates(
                theta=theta,
                epsilon=args.epsilon,
                k=args.k,
                coeff_bound=args.bound,
                max_results=args.max_results,
            )
    elif args.k is not None:
        candidates = enumerate_lattice_candidates(
            target,
            epsilon=args.epsilon,
            k=args.k,
            coeff_bound=args.bound,
            max_results=args.max_results,
        )
    else:
        candidates = search_k_range(
            target,
            epsilon=args.epsilon,
            k_min=args.k_min,
            k_max=args.k_max,
            coeff_bound=args.bound,
            max_results=args.max_results,
        )

    count = 0
    for candidate in candidates:
        count += 1
        distance = diamond_distance_su2(candidate.u1, candidate.u2, *target)
        print(
            f"#{count}: k={candidate.k} "
            f"coeffs1={candidate.coeffs1} coeffs2={candidate.coeffs2} "
            f"u1={candidate.u1:.17g} u2={candidate.u2:.17g} "
            f"diamond={distance:.3e}"
        )

    if count == 0:
        print("No candidates found. Try increasing --k or --bound.")
    return 0


def _search_rz_unit_k_range(
    theta: float,
    epsilon: float,
    k_min: int,
    k_max: int,
    coeff_bound: int | None = None,
    max_results: int | None = None,
) -> Iterator[Candidate]:
    """Search increasing k values for the Rz unit-circle special case."""

    if k_min < 0 or k_max < k_min:
        raise ValueError("expected 0 <= k_min <= k_max")

    for k in range(k_min, k_max + 1):
        layer = list(
            search_rz_unit_candidates(
                theta=theta,
                epsilon=epsilon,
                k=k,
                coeff_bound=coeff_bound,
                max_results=max_results,
            )
        )
        if layer:
            yield from layer
            return


if __name__ == "__main__":
    raise SystemExit(main())
