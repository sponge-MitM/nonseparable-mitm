"""Condition-first local P_S catalogue, scoped to the actual prior atom language.
No arbitrary B loop and no output-preimage construction generates candidates.
The fixed input-function bank translates existing 420 XOR1/2 circuit-bit atoms
into x-polynomials and includes every literal original user equation, both RHS.
Semantic C states are generated ONLY by intersecting one listed input equation,
with an exact halving test at every step. Outputs are computed afterwards.
q is the target matching-input equation count, NEVER the table's auxiliary n.
One canonical equation path per C; not all syntactic systems or all Boolean C.
"""

from pathlib import Path
import argparse, collections, json
import local_catalog as lc
import lift_profiles as lp

FULL = (1 << 32) - 1
# The RHS-free original polynomials; these are copied from the seven examples,
# not derived by taking a B inverse image. Bit m denotes coefficient of x^m.
USER_EQUATIONS = [
    ("E1.1", (9, 1, 8, 17, 24), 1),
    ("E2.1", (2, 4, 16, 24), 1),
    ("E3.1", (2, 8, 16, 3, 18), 0),
    ("E4.1", (1, 2, 4), 0),
    ("E4.2", (1, 8, 16), 0),
    ("E5.1", (8,), 1),
    ("E5.2", (2, 4), 1),
    ("E6.1", (1, 10), 1),
    ("E6.2", (1, 8, 16), 1),
    ("E7.1", (1,), 1),
    ("E7.2", (16,), 0),
    ("E7.3", (2, 4), 1),
]


def monomial_coeff(monomials):
    out = 0
    for m in monomials:
        out ^= 1 << m
    return out


def atom_bank():
    semantic = {}
    for aid, (D, physical, rhs) in enumerate(lp.ATOMS):
        predicate = FULL ^ D
        truth = predicate if rhs == 0 else D
        # D encodes f==rhs. Recover RHS-free f, preserving constant explicitly.
        truth = (FULL ^ D) if rhs == 0 else D
        coeff = lc.anf_mask(truth)
        key = (coeff, rhs)
        semantic.setdefault(
            key, {"function_anf_mask32": coeff, "rhs": rhs, "domain32": D, "source_aliases": []}
        )["source_aliases"].append(
            {"kind": "existing_circuit_atom", "atom_id": aid, "refs": lp.bitrefs(physical)}
        )
    for alias, monomials, rhs_original in USER_EQUATIONS:
        coeff = monomial_coeff(monomials)
        truth = lc.anf_mask(coeff)
        for rhs in (0, 1):
            D = truth if rhs else FULL ^ truth
            key = (coeff, rhs)
            semantic.setdefault(
                key, {"function_anf_mask32": coeff, "rhs": rhs, "domain32": D, "source_aliases": []}
            )["source_aliases"].append(
                {
                    "kind": "literal_original_input_equation",
                    "id": alias,
                    "original_rhs": rhs_original,
                }
            )
    rows = []
    # Equivalent equations (constant moved across '=') share D; aliases survive.
    by_domain = {}
    for r in semantic.values():
        D = r["domain32"]
        if D in (0, FULL):
            continue
        coeff = r["function_anf_mask32"]
        rhs = r["rhs"]
        item = {
            "function_anf_mask32": coeff,
            "rhs": rhs,
            "input_support_mask5": lc.support_truth(lc.anf_mask(coeff)),
            "domain32": D,
            "source_aliases": r["source_aliases"],
        }
        if D in by_domain:
            old = by_domain[D]
            old["source_aliases"] += item["source_aliases"]
            if (coeff, rhs) < (old["function_anf_mask32"], old["rhs"]):
                old["function_anf_mask32"] = coeff
                old["rhs"] = rhs
                old["input_support_mask5"] = item["input_support_mask5"]
        else:
            by_domain[D] = item
    for i, D in enumerate(sorted(by_domain)):
        r = by_domain[D]
        r["id"] = i
        r["input_equation"] = lc.anf_text(r["function_anf_mask32"], "x") + " = " + str(r["rhs"])
        rows.append(r)
    return rows


def build():
    atoms = atom_bank()
    front = {FULL: ()}
    levels = [{"q": 0, "distinct_input_domains": 1}]
    qualified = []
    parent_certs = {}
    ps = [lc.ps(a) for a in range(32)]
    for q in range(1, 5):
        nex = {}
        for D, path in sorted(front.items()):
            size = D.bit_count()
            for atom in atoms:
                C = D & atom["domain32"]
                if 2 * C.bit_count() != size:
                    continue
                candidate = path + (atom["id"],)
                old = nex.get(C)
                if old is None or candidate < old:
                    nex[C] = candidate
        front = nex
        hits = 0
        for C, path in sorted(front.items()):
            inputs = [a for a in range(32) if C >> a & 1]
            outputs = sorted({ps[a] >> 1 for a in inputs})
            if 2 * len(outputs) != len(inputs):
                continue
            B = sum(1 << v for v in outputs)
            assert 0 < B < 65535
            prefix = [FULL]
            equations = []
            for aid in path:
                atom = atoms[aid]
                prefix.append(prefix[-1] & atom["domain32"])
                equations.append(
                    {
                        "atom_id": aid,
                        "function_anf_mask32": atom["function_anf_mask32"],
                        "rhs": atom["rhs"],
                        "input_equation": atom["input_equation"],
                    }
                )
            assert all(2 * b.bit_count() == a.bit_count() for a, b in zip(prefix, prefix[1:]))
            truth = C
            support = lc.support_truth(truth)
            qualified.append(
                {
                    "id": f"CF-{B:04x}",
                    "type": "type2",
                    "n": 0,
                    "q_matching_input_equations": q,
                    "matching_input_equations": equations,
                    "prefix_input_domain_masks32": prefix,
                    "prefix_input_domain_sizes": [D.bit_count() for D in prefix],
                    "input_domain32": C,
                    "input_count": len(inputs),
                    "m_remaining_input_exponent": 5 - q,
                    "actual_output_words": outputs,
                    "actual_output_mask16": B,
                    "output_count": len(outputs),
                    "selected_x_mask5": support,
                    "selected_x": [i for i in range(5) if support >> i & 1],
                    "k": support.bit_count(),
                    "matching_predicate_anf_mask32": lc.anf_mask(C),
                    "passes_every_prefix_halving": True,
                    "passes_exact_half": True,
                    "counting": "one accepted input set C, one canonical equation path and exact minimal membership support; not every syntactic path",
                }
            )
            hits += 1
        levels.append(
            {"q": q, "distinct_input_domains": len(front), "qualified_output_half_domains": hits}
        )
    rows = sorted(
        qualified, key=lambda r: (r["q_matching_input_equations"], r["actual_output_mask16"])
    )
    assert len({r["input_domain32"] for r in rows}) == len(rows)
    # Coverage is checked only AFTER the generic input-bank search, never seeded B.
    checks = []
    from direct_input_relations import examples as original_examples

    for e in original_examples(ps):
        matched = [r for r in rows if r["input_domain32"] == e["truth_mask32"]]
        assert len(matched) == 1, (e["id"], e["B_mask16"])
        checks.append(
            {
                "example_id": e["id"],
                "matching_catalogue_id": matched[0]["id"],
                "B_mask16": e["B_mask16"],
                "q_original_equation_count": e["matching_equation_count"],
                "input_count": e["input_count"],
                "output_count": e["output_count"],
                "covered": True,
            }
        )
    return {
        "scope": {
            "candidate_generation": "forward intersection of a fixed bank of actual input-equation predicates; NO arbitrary B enumeration",
            "fixed_bank": "all existing 420 one/two A/T/V/S circuit-bit XOR equations translated to target-input polynomials, UNION literal equations in the seven user examples; RHS0/1; duplicates by semantic equation retained as source aliases",
            "matching_input_equation_limit_q": 4,
            "q_not_auxiliary_n": True,
            "table_n": "extra upstream auxiliary E literal equation count as before; matching-input equations are not auxiliary E",
            "step_rule": "nonempty Dj=D(j-1) intersect (f_j(x)=rhs_j) AND 2*|Dj|=|D(j-1)|",
            "output_rule": "compute Y=last4(P_S(Dq)) AFTER generating Dq; keep iff 2*|Y|=|Dq|",
            "counting": "one distinct accepted input C, canonical literal halving path; complementary B distinct; optimized membership support, not union of separately evaluated intermediate equation functions",
            "completeness": "exhaustive accepted C within this declared atom bank and q<=4 only; not all Boolean predicates, not all quadratic equations, not all syntactic paths or globally optimal upstream implementations",
        },
        "atom_bank": atoms,
        "levels": levels,
        "counts": {
            "type2_input_domains": len(rows),
            "by_q": dict(
                sorted(collections.Counter(r["q_matching_input_equations"] for r in rows).items())
            ),
        },
        "original_seven_coverage": checks,
        "relations": rows,
    }


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--data", type=Path, default=Path(__file__).resolve().parent)
    a = p.parse_args()
    d = build()
    a.data.mkdir(parents=True, exist_ok=True)
    (a.data / "condition_first_catalog.json").write_text(
        json.dumps(d, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    print(json.dumps({"counts": d["counts"], "levels": d["levels"]}, ensure_ascii=False))


if __name__ == "__main__":
    main()
