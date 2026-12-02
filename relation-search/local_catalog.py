#!/usr/bin/env python3
"""Exhaustive local output-restriction catalog for the complete 5-bit Ascon P_S.

No old relation tables, examples, third-party packages, or floating cost
approximations enter enumeration. Only the P_S definition below is used.

Run: python local_catalog.py                 # build and self-test JSON
     python local_catalog.py --self-test     # minimal 32-input self-test
     python local_catalog.py --check         # rebuild and compare entire JSON

Bit order: integer z encodes (z0,...,z[n-1]) with z_i=(z>>i)&1.
A truth mask's bit z is the function value at z. An ANF coefficient
mask's bit m is the coefficient of product(z_i for i in bits(m));
m=0 denotes the constant 1. Thus the compact ANF is exact and lossless.
"""

from __future__ import annotations

import argparse
import json
import math
import time
from collections import Counter
from pathlib import Path

MASK32 = (1 << 32) - 1
FULL16 = (1 << 16) - 1
LOW = tuple(sum(1 << z for z in range(32) if not ((z >> j) & 1)) for j in range(5))
HERE = Path(__file__).resolve().parent
OUTPUT = HERE / "local_catalog.json"


def bits(z: int, n: int = 5) -> tuple[int, ...]:
    return tuple((z >> j) & 1 for j in range(n))


def pack(values) -> int:
    return sum(v << j for j, v in enumerate(values))


def prechi(x: int) -> int:
    x0, x1, x2, x3, x4 = bits(x)
    return pack((x0 ^ x4, x1, x1 ^ x2, x3, x3 ^ x4))


def inverse_prechi(t: int) -> int:
    t0, t1, t2, t3, t4 = bits(t)
    return pack((t0 ^ t3 ^ t4, t1, t1 ^ t2, t3, t3 ^ t4))


def ps_from_t(t: int) -> int:
    tt = bits(t)
    v = tuple(tt[j] ^ ((1 ^ tt[(j + 1) % 5]) * tt[(j + 2) % 5]) for j in range(5))
    return pack((v[0] ^ v[4], v[1] ^ v[0], 1 ^ v[2], v[2] ^ v[3], v[4]))


def ps(x: int) -> int:
    return ps_from_t(prechi(x))


def reference_ps(x: int) -> int:
    """Independent direct implementation of the supplied complete P_S."""
    a, b, c, d, e = bits(x)
    t = [a ^ e, b, b ^ c, d, d ^ e]
    v = [t[j] ^ ((1 ^ t[(j + 1) % 5]) * t[(j + 2) % 5]) for j in range(5)]
    y = [v[0] ^ v[4], v[1] ^ v[0], 1 ^ v[2], v[2] ^ v[3], v[4]]
    return sum(y[j] << j for j in range(5))


def anf_mask(truth: int) -> int:
    """Five-variable GF(2) Moebius transform, also its own inverse."""
    value = truth
    for j in range(5):
        value ^= (value & LOW[j]) << (1 << j)
    return value & MASK32


def support_truth(truth: int) -> int:
    """Exact essential support: some derivative in direction e_j is 1."""
    return sum(1 << j for j in range(5) if (truth ^ (truth >> (1 << j))) & LOW[j])


def support_anf(coefficients: int) -> int:
    support = 0
    while coefficients:
        low = coefficients & -coefficients
        support |= low.bit_length() - 1
        coefficients ^= low
    return support


def support_indices(support: int) -> list[int]:
    return [j for j in range(5) if support >> j & 1]


def anf_text(coefficients: int, prefix: str) -> str:
    terms = []
    for m in range(32):
        if coefficients >> m & 1:
            terms.append("*".join(prefix + str(j) for j in range(5) if m >> j & 1) if m else "1")
    return " ^ ".join(terms) or "0"


def function_record(truth: int, prefix: str) -> dict:
    coeff = anf_mask(truth)
    support = support_truth(truth)
    assert support == support_anf(coeff)
    return {
        "truth_mask32": truth,
        "support_mask5": support,
        "support": support_indices(support),
        "support_count": support.bit_count(),
        "anf_coeff_mask32": coeff,
        "anf": anf_text(coeff, prefix),
        "algebraic_degree": max((m.bit_count() for m in range(32) if coeff >> m & 1), default=0),
        "weight": truth.bit_count(),
        "balanced": truth.bit_count() == 16,
    }


def self_test() -> dict:
    """Minimal self-test explicitly covering all 32 complete P_S inputs and b0."""
    px = [ps(z) for z in range(32)]
    pt = [ps_from_t(z) for z in range(32)]
    assert sorted(px) == list(range(32)), "complete P_S is not a permutation"
    assert sorted(pt) == list(range(32)), "t-coordinate P_S is not a permutation"
    assert sorted(prechi(z) for z in range(32)) == list(range(32))
    expected_b0_x_anf = sum(1 << m for m in (1, 2, 4, 8, 3, 6, 18))
    expected_b0_t_anf = sum(1 << m for m in (1, 2, 4, 16, 3, 6))
    for z in range(32):
        assert ps(z) == reference_ps(z)
        assert inverse_prechi(prechi(z)) == z
        assert prechi(inverse_prechi(z)) == z
        assert ps_from_t(z) == ps(inverse_prechi(z))
        x0, x1, x2, x3, x4 = bits(z)
        b0 = x0 ^ x1 ^ x2 ^ x3 ^ (x0 * x1) ^ (x1 * x2) ^ (x1 * x4)
        assert (ps(z) & 1) == b0, "complete-P_S b0 expression mismatch"
        t0, t1, t2, t3, t4 = bits(z)
        b0t = t0 ^ t1 ^ t2 ^ t4 ^ (t0 * t1) ^ (t1 * t2)
        assert (ps_from_t(z) & 1) == b0t
    b0x_truth = sum((ps(z) & 1) << z for z in range(32))
    b0t_truth = sum((ps_from_t(z) & 1) << z for z in range(32))
    assert anf_mask(b0x_truth) == expected_b0_x_anf
    assert anf_mask(b0t_truth) == expected_b0_t_anf
    for j in range(32):
        one = 1 << j
        assert anf_mask(anf_mask(one)) == one
    for mapping in (px, pt):
        assert Counter(y >> 1 for y in mapping) == Counter({b: 2 for b in range(16)})
    return {
        "complete_ps_inputs_checked": 32,
        "complete_ps_permutation": True,
        "prechi_permutation_and_inverse": True,
        "b0_expression_both_coordinates": True,
        "all_projection_fibers_size": 2,
        "mobius_basis_checks": 32,
    }


def type1() -> dict:
    functions = {}
    predicates = []
    for prefix, mapping in (("x", ps), ("t", ps_from_t)):
        truth = sum((mapping(z) & 1) << z for z in range(32))
        functions[prefix] = function_record(truth, prefix)
    for value in (0, 1):
        coordinates = {}
        for prefix in ("x", "t"):
            truth = functions[prefix]["truth_mask32"]
            coordinates[prefix] = function_record(truth if value else truth ^ MASK32, prefix)
        predicates.append(
            {
                "output_value": value,
                "output_mask2": 1 << value,
                "output_cardinality": 1,
                "balanced": True,
                "codimension_exact": "log2(2/1)",
                "codimension_bits": 1,
                "coordinates": coordinates,
            }
        )
    return {
        "controlled_output": ["y0"],
        "function_y0": functions,
        "predicate_count": 2,
        "predicates": predicates,
        "b0_x_expression": "x0 ^ x1 ^ x2 ^ x3 ^ x0*x1 ^ x1*x2 ^ x1*x4",
        "b0_t_expression": "t0 ^ t1 ^ t2 ^ t4 ^ t0*t1 ^ t1*t2",
    }


def build_catalog() -> dict:
    validation = self_test()
    basis = {}
    for coordinate, mapping in (("x", ps), ("t", ps_from_t)):
        truth = [sum(1 << z for z in range(32) if mapping(z) >> 1 == b) for b in range(16)]
        assert all(v.bit_count() == 2 for v in truth)
        assert sum(truth) == MASK32
        basis[coordinate] = (truth, [anf_mask(v) for v in truth])
    states = {coordinate: ([0] * 65536, [0] * 65536) for coordinate in ("x", "t")}
    stats = {
        coordinate: {
            "by_support_count": [0] * 6,
            "by_support_count_and_size": [[0] * 17 for _ in range(6)],
        }
        for coordinate in ("x", "t")
    }
    sizes = {
        str(k): {
            "candidate_count": math.comb(16, k),
            "balanced": k == 8,
            "codimension_exact": "log2(16/" + str(k) + ")",
            "codimension_bits": math.log2(16 / k),
            "input_truth_weight": 2 * k,
        }
        for k in range(1, 16)
    }
    candidates = []
    for bmask in range(1, FULL16 + 1):
        low = bmask & -bmask
        b = low.bit_length() - 1
        previous = bmask ^ low
        coordinate_values = []
        for coordinate in ("x", "t"):
            truths, anfs = states[coordinate]
            basis_truth, basis_anf = basis[coordinate]
            truth = truths[previous] ^ basis_truth[b]
            coeff = anfs[previous] ^ basis_anf[b]
            truths[bmask] = truth
            anfs[bmask] = coeff
            support = support_truth(truth)
            # Independent exact support and ANF checks for EVERY candidate.
            assert coeff == anf_mask(truth)
            assert support == support_anf(coeff)
            coordinate_values.extend((truth, support, coeff))
        if bmask == FULL16:
            assert coordinate_values == [MASK32, 0, 1, MASK32, 0, 1]
            continue
        size = bmask.bit_count()
        assert coordinate_values[0].bit_count() == 2 * size
        assert coordinate_values[3].bit_count() == 2 * size
        candidates.append(
            [bmask, size, size == 8, sizes[str(size)]["codimension_exact"], *coordinate_values]
        )
        for coordinate, support in (("x", coordinate_values[1]), ("t", coordinate_values[4])):
            count = support.bit_count()
            stats[coordinate]["by_support_count"][count] += 1
            stats[coordinate]["by_support_count_and_size"][count][size] += 1
    assert len(candidates) == 65534
    for coordinate in ("x", "t"):
        assert sum(stats[coordinate]["by_support_count"]) == 65534
        for k in range(1, 16):
            assert sum(
                row[k] for row in stats[coordinate]["by_support_count_and_size"]
            ) == math.comb(16, k)
        truths, anfs = states[coordinate]
        for bmask in range(1, FULL16):
            assert truths[bmask ^ FULL16] == truths[bmask] ^ MASK32
            assert anfs[bmask ^ FULL16] == anfs[bmask] ^ 1
    validation.update(
        {
            "type2_candidates_checked": 65534,
            "coordinate_records_checked": 131068,
            "all_anf_transforms_exact": True,
            "all_supports_checked_truth_derivatives_vs_anf": True,
            "all_cardinalities_and_complements_checked": True,
        }
    )
    return {
        "schema_version": 1,
        "definition": {
            "scope": "Complete supplied P_S, not chi-only and not separate nonlinear conditions",
            "prechi": "t=(x0^x4,x1,x1^x2,x3,x3^x4)",
            "chi": "v[j]=t[j]^((1^t[(j+1)%5])*t[(j+2)%5])",
            "postchi": "y=(v0^v4,v1^v0,1^v2,v2^v3,v4)",
            "integer_encoding": "little-endian: integer bit j is coordinate j",
            "output_projection_encoding": "b=y1+2*y2+4*y3+8*y4; B mask bit b denotes b in B",
            "truth_mask_encoding": "unsigned 32-bit integer; bit z is predicate at coordinate assignment z",
            "support_mask_encoding": "5-bit integer; bit j iff coordinate j is essential; indices 0..4",
            "anf_encoding": "unsigned 32-bit coefficient mask; bit m denotes product of coordinate j for set bits j of m; m=0 is constant 1",
            "balanced": "truth weight 16, equivalently |B|=8 for type2",
            "codimension": "exact set-restriction information log2(16/|B|); not number of equations or nonlinear conditions",
            "support_caution": "Essential support of an output-membership predicate is NOT the number of input bits determining all four outputs.",
            "coordinate_caution": "t supports are in prechi coordinates; t_i may combine multiple x coordinates.",
            "sampling": "uniform 5-bit input; complete P_S permutation gives each four-bit projection exactly two preimages",
        },
        "types": {
            "type1": type1(),
            "type2": {
                "controlled_output": ["y1", "y2", "y3", "y4"],
                "predicate": "P_B(z)=[P_S(z)[1:5] in B]; t uses P_S(inverse_prechi(t))",
                "candidate_count": 65534,
                "coordinate_record_count": 131068,
                "columns": [
                    "output_mask16",
                    "cardinality",
                    "balanced",
                    "codimension_exact",
                    "x_truth_mask32",
                    "x_support_mask5",
                    "x_anf_coeff_mask32",
                    "t_truth_mask32",
                    "t_support_mask5",
                    "t_anf_coeff_mask32",
                ],
                "ordering": "ascending output_mask16, all integers 1..65534, no quotienting or discarded candidates",
                "cardinality_metadata": sizes,
                "candidates": candidates,
                "statistics": stats,
                "statistics_indexing": "by_support_count[s]; by_support_count_and_size[s][k], s=0..5,k=0..16; boundary columns zero",
            },
        },
        "validation": validation,
    }


def print_summary(catalog: dict, elapsed: float) -> None:
    t2 = catalog["types"]["type2"]
    print(
        "type2 candidates:",
        t2["candidate_count"],
        "; coordinate records:",
        t2["coordinate_record_count"],
    )
    for coordinate in ("x", "t"):
        stats = t2["statistics"][coordinate]
        print(coordinate, "support counts [0..5]:", stats["by_support_count"])
        print(coordinate, "nonzero joint rows s -> {size: count}:")
        for s, row in enumerate(stats["by_support_count_and_size"]):
            nonzero = {k: v for k, v in enumerate(row) if v}
            if nonzero:
                print(" ", s, nonzero)
    print("size counts [1..15]:", [math.comb(16, k) for k in range(1, 16)])
    print("type1 y0 x:", catalog["types"]["type1"]["function_y0"]["x"])
    print("type1 y0 t:", catalog["types"]["type1"]["function_y0"]["t"])
    print("validation:", json.dumps(catalog["validation"], sort_keys=True))
    print("elapsed_seconds:", round(elapsed, 3))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument(
        "--self-test",
        action="store_true",
        help="32-input complete P_S/permutation/b0 tests; no file writes",
    )
    group.add_argument(
        "--check",
        action="store_true",
        help="regenerate independently and compare every stored field; no file writes",
    )
    args = parser.parse_args()
    started = time.perf_counter()
    if args.self_test:
        print(json.dumps(self_test(), sort_keys=True))
        return
    catalog = build_catalog()
    if args.check:
        with OUTPUT.open("r", encoding="utf-8") as stream:
            stored = json.load(stream)
        assert stored == catalog, "stored JSON differs from exact exhaustive regeneration"
        print(
            "PASS: every saved candidate, coordinate mask, support, ANF and statistic matches exact regeneration"
        )
    else:
        with OUTPUT.open("w", encoding="utf-8", newline="\n") as stream:
            json.dump(catalog, stream, ensure_ascii=False, separators=(",", ":"), allow_nan=False)
            stream.write("\n")
        print("wrote:", OUTPUT, "bytes:", OUTPUT.stat().st_size)
    print_summary(catalog, time.perf_counter() - started)


if __name__ == "__main__":
    main()
