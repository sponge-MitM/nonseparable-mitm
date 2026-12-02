"""Export actual n=0 relations at the INPUT of the target complete P_S.
These are relations in their own right, not merely seeds for upstream lifting.
Matching predicates do NOT count as auxiliary equations. x_i is target U[0][i].
Every proper nonempty B is retained once, with its exact minimal x-coordinate
support; redundant selected supersets and complementary type1 values are not
counted as additional implementations. No claim of global multi-layer optimality.
"""

from pathlib import Path
import argparse, collections, json
import local_catalog as lc

HERE = Path(__file__).resolve().parent
EXAMPLES = [
    (
        "E1",
        "x0*x3 XOR (x0 XOR x3)*(1 XOR x4) = 1",
        lambda x: (x[0] * x[3] ^ ((x[0] ^ x[3]) * (1 ^ x[4]))) == 1,
        16,
        8,
        False,
    ),
    (
        "E2",
        "x1 XOR x2 XOR x4 XOR x3*x4 = 1",
        lambda x: (x[1] ^ x[2] ^ x[4] ^ (x[3] * x[4])) == 1,
        16,
        8,
        False,
    ),
    (
        "E3",
        "x1 XOR x3 XOR x4 XOR x0*x1 XOR x1*x4 = 0",
        lambda x: (x[1] ^ x[3] ^ x[4] ^ (x[0] * x[1]) ^ (x[1] * x[4])) == 0,
        16,
        8,
        False,
    ),
    (
        "E4",
        "x0 XOR x1 XOR x2 = 0; x0 XOR x3 XOR x4 = 0",
        lambda x: (x[0] ^ x[1] ^ x[2]) == 0 and (x[0] ^ x[3] ^ x[4]) == 0,
        8,
        4,
        True,
    ),
    ("E5", "x3 = 1; x1 XOR x2 = 1", lambda x: x[3] == 1 and (x[1] ^ x[2]) == 1, 8, 4, True),
    (
        "E6",
        "x0 XOR x1*x3 = 1; x0 XOR x3 XOR x4 = 1",
        lambda x: (x[0] ^ (x[1] * x[3])) == 1 and (x[0] ^ x[3] ^ x[4]) == 1,
        8,
        4,
        False,
    ),
    (
        "E7",
        "x0 = 1; x4 = 0; x1 XOR x2 = 1",
        lambda x: x[0] == 1 and x[4] == 0 and (x[1] ^ x[2]) == 1,
        4,
        2,
        True,
    ),
]


def own_ps(a):
    # Deliberately separate literal full P_S used by verification.
    x = [(a >> i) & 1 for i in range(5)]
    x[0] ^= x[4]
    x[4] ^= x[3]
    x[2] ^= x[1]
    q = [(1 ^ x[i]) & x[(i + 1) % 5] for i in range(5)]
    x = [x[i] ^ q[(i + 1) % 5] for i in range(5)]
    x[1] ^= x[0]
    x[0] ^= x[4]
    x[3] ^= x[2]
    x[2] ^= 1
    return sum(v << i for i, v in enumerate(x))


def essential(truth):
    # No use of the generator's derivative/support implementation.
    return [
        j
        for j in range(5)
        if any(((truth >> a) ^ (truth >> (a ^ (1 << j)))) & 1 for a in range(32))
    ]


def word(q):
    return "".join(str((q >> i) & 1) for i in range(4))


def examples(mapping):
    out = []
    for name, text, p, expected_c, expected_b, linear in EXAMPLES:
        C = [a for a in range(32) if p(lc.bits(a))]
        B = sorted({mapping[a] >> 1 for a in C})
        pre = [a for a in range(32) if mapping[a] >> 1 in B]
        assert len(C) == expected_c and len(B) == expected_b and pre == C, (name, C, B, pre)
        truth = sum(1 << a for a in C)
        support = essential(truth)
        out.append(
            dict(
                id=name,
                type="type2",
                n=0,
                auxiliary_conditions=[],
                matching_equations=text,
                matching_equation_count=text.count(";") + 1,
                k=len(support),
                selected_x=support,
                equations_affine=linear,
                input_count=len(C),
                output_count=len(B),
                input_words=C,
                B=B,
                B_words=[word(q) for q in B],
                B_mask16=sum(1 << q for q in B),
                truth_mask32=truth,
                exact_equivalence=True,
            )
        )
    return out


def build():
    mapping = [lc.ps(a) for a in range(32)]
    first_truth = sum((mapping[a] & 1) << a for a in range(32))
    first = dict(
        id="D1",
        type="type1",
        n=0,
        k=5,
        union=5,
        selected_x=list(range(5)),
        auxiliary_conditions=[],
        function_anf=lc.anf_mask(first_truth),
        truth_mask32=first_truth,
        target_values=[0, 1],
    )
    rows = []
    hist = collections.Counter()
    for b in range(1, 65535):
        truth = sum(((b >> (mapping[a] >> 1)) & 1) << a for a in range(32))
        support = lc.support_truth(truth)
        k = support.bit_count()
        rows.append([b, support, k, truth, lc.anf_mask(truth), truth.bit_count(), b.bit_count()])
        hist[k] += 1
    data = {
        "scope": "all proper nonempty B at the input of one complete target P_S, one minimal x-coordinate implementation per B",
        "coordinate": "x_i=target U[0][i]; a=sum(x_i*2**i); q=y1+2*y2+4*y3+8*y4",
        "n_definition": "literal number of separately imposed auxiliary equations E, not rank; displayed matching predicates never increment n",
        "selected_layer": "target_P_S_input_U",
        "n": 0,
        "counts": {"type1": 1, "type2": len(rows), "total": 1 + len(rows)},
        "type1": first,
        "type2_columns": [
            "B_mask16",
            "selected_x_mask5",
            "k",
            "predicate_truth_mask32",
            "predicate_anf_mask32",
            "input_count",
            "output_count",
        ],
        "type2": rows,
        "type2_k_histogram": dict(sorted(hist.items())),
        "user_examples": examples(mapping),
        "no_constraint_reference": {
            "B_mask16": 65535,
            "input_count": 32,
            "output_count": 16,
            "n": 0,
            "k": 0,
            "counted_as_matching": False,
            "reason": "constant accept; no filtering; displayed as reference only",
        },
    }
    return data


def verify(data):
    mapping = [own_ps(a) for a in range(32)]
    assert len(set(mapping)) == 32
    assert data["coordinate"].startswith("x_i=target U[0][i]") and data["n"] == 0
    f = data["type1"]
    truth = sum((mapping[a] & 1) << a for a in range(32))
    assert f["truth_mask32"] == truth and f["selected_x"] == essential(truth) == list(range(5))
    assert lc.anf_mask(f["function_anf"]) == truth and f["n"] == 0 and f["k"] == 5
    assert len(data["type2"]) == 65534
    checks = 0
    hist = collections.Counter()
    for expected, row in enumerate(data["type2"], 1):
        b, s, k, t, anf, cnt, bs = row
        assert b == expected
        actual = [(b >> (mapping[a] >> 1)) & 1 for a in range(32)]
        independent_truth = sum(v << a for a, v in enumerate(actual))
        support = essential(independent_truth)
        assert t == independent_truth and s == sum(1 << j for j in support) and k == len(support)
        assert lc.anf_mask(anf) == t and cnt == sum(actual) == 2 * bs and bs == b.bit_count()
        assert 0 < cnt < 32
        # Build selected-key table and check it covers all 32 inputs exactly.
        keys = {}
        for a, v in enumerate(actual):
            key = a & s
            assert key not in keys or keys[key] == v
            keys[key] = v
            checks += 1
        # Every retained variable is necessary; full 5-bit completion is not charged.
        assert all(any(actual[a] != actual[a ^ (1 << j)] for a in range(32)) for j in support)
        hist[k] += 1
    assert {str(k): v for k, v in sorted(hist.items())} == {
        str(k): v for k, v in data["type2_k_histogram"].items()
    }
    assert data["user_examples"] == examples(mapping)
    assert data["counts"] == {"type1": 1, "type2": 65534, "total": 65535}
    return {
        "status": "PASS direct complete P_S finite-domain verification",
        "type1_functions": 1,
        "type2_predicates": 65534,
        "truth_checks": checks + 32,
        "type2_k_histogram": dict(sorted(hist.items())),
        "user_examples_checked": 7,
        "all_zero_auxiliary": True,
        "all_k_at_most_5": True,
        "reference_row_not_counted": True,
        "completeness": "all 65534 proper nonempty B; one minimal original-input coordinate support each; not all possible multilayer/superset implementations",
    }


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--out-dir", type=Path, default=HERE)
    p.add_argument("--verify", type=Path)
    a = p.parse_args()
    data = json.loads(a.verify.read_text(encoding="utf-8")) if a.verify else build()
    result = verify(data)
    if not a.verify:
        (a.out_dir / "direct_input_relations.json").write_text(
            json.dumps(data, ensure_ascii=False, indent=2), encoding="utf-8"
        )
    (a.out_dir / "direct_input_verification.json").write_text(
        json.dumps(result, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    print(json.dumps(result, ensure_ascii=False))


if __name__ == "__main__":
    main()
