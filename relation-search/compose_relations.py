"""Compose and classify exactly the two output-relation types.
Uses real profile witnesses, keeps invalid/degenerate cases out of the final table.
"""

import copy, json, math, itertools
from pathlib import Path
import local_catalog as lc

HERE = Path(__file__).resolve().parent
OFF = ((19, 28), (61, 39), (1, 6), (10, 17), (7, 41))
POSITIONS = sorted({0} | {z for p in OFF for z in p})


def ps(a):
    return lc.ps(a)


def conv(a, b):
    out = [0] * 32
    for x, c in enumerate(a):
        if c:
            for y, d in enumerate(b):
                if d:
                    out[x ^ y] += c * d
    return out


def exact_weights(row):
    profiles = {p["z"]: p for p in row["locals"]}
    counts = [1] + [0] * 31
    for z in POSITIONS:
        p = profiles.get(z)
        domain = p["domain32"] if p else 0xFFFFFFFF
        local = [0] * 32
        for a in range(32):
            if not (domain >> a) & 1:
                continue
            s = ps(a)
            u = 0
            for i, (r, t) in enumerate(OFF):
                if z in (0, r, t):
                    u |= ((s >> i) & 1) << i
            local[u] += 1
        counts = conv(counts, local)
    guards = row.get("terminal_guards", [])

    def allowed(u):
        for g in guards:
            if (sum((u >> i) & 1 for i in g["lanes"]) & 1) != g["rhs"]:
                return False
        return True

    aux = sum(c for u, c in enumerate(counts) if allowed(u))
    if row["type"] == "type1":
        g = lambda u: ((ps(u) & 1) == row["output_value"])
    else:
        g = lambda u: bool((row["output_mask16"] >> (ps(u) >> 1)) & 1)
    hit = sum(c for u, c in enumerate(counts) if allowed(u) and g(u))
    base = 1 << 55
    return {
        "root_bits": 55,
        "aux_count": str(aux),
        "root_count": str(base),
        "target_hit_count": str(hit),
        "p_aux_exact": f"{aux}/{base}",
        "p_target_given_aux_exact": f"{hit}/{aux}",
        "aux_filter_bits": 55 - math.log2(aux) if aux else None,
        "target_filter_bits": -math.log2(hit / aux) if aux and hit else None,
        "nondegenerate": 0 < hit < aux,
        "controlled_output_image": (
            sorted({ps(u) >> 1 for u, c in enumerate(counts) if c and allowed(u) and g(u)})
            if row["type"] == "type2"
            else None
        ),
    }


def evaluate_from_selected(row, selected_by_z):
    """Evaluate the exact accepted-key predicate, using only listed selected A bits.
    selected_by_z[z] is an integer key in the original five coordinate positions.
    Reachability/auxiliary membership must be enforced by the caller.
    """
    u = 0
    for profile in row["locals"]:
        z = profile["z"]
        key = int(selected_by_z[z]) & profile["selected_A_mask5"]
        entries = {entry["key"]: entry["values"] for entry in profile["table"]}
        if key not in entries:
            raise ValueError("unreachable local selected key")
        for i in profile["required_lanes"]:
            if entries[key][str(i)]:
                u ^= 1 << i
    return (row["input_predicate_truth_mask32"] >> u) & 1


def test_executable_relations(rows):
    import random

    rng = random.Random(20261116)
    checks = 0
    for row in rows:
        successes = 0
        for _ in range(128):
            aa = {z: rng.randrange(32) for z in POSITIONS}
            for profile in row["locals"]:
                aa[profile["z"]] = rng.choice(
                    [a for a in range(32) if (profile["domain32"] >> a) & 1]
                )
            u = 0
            for i, (r, s) in enumerate(OFF):
                u |= (((ps(aa[0]) >> i) ^ (ps(aa[r]) >> i) ^ (ps(aa[s]) >> i)) & 1) << i
            if any(
                (sum((u >> i) & 1 for i in guard["lanes"]) & 1) != guard["rhs"]
                for guard in row.get("terminal_guards", [])
            ):
                continue
            expect = (
                int((ps(u) & 1) == row["output_value"])
                if row["type"] == "type1"
                else ((row["output_mask16"] >> (ps(u) >> 1)) & 1)
            )
            got = evaluate_from_selected(
                row, {p["z"]: aa[p["z"]] & p["selected_A_mask5"] for p in row["locals"]}
            )
            assert got == expect, (row["id"], u, got, expect)
            successes += 1
            checks += 1
        assert successes > 0, row["id"]
    return {
        "executable_lookup_samples": checks,
        "seed": 20261116,
        "role": "implementation regression only; exact correctness is separately certified",
    }


def main():
    data = json.loads((HERE / "lift_results.json").read_text(encoding="utf-8"))
    catalog = json.loads((HERE / "local_catalog.json").read_text(encoding="utf-8"))
    allrows = []
    # Ordinary complete local profile witnesses. They are exact predicate evaluators under local E.
    for base in data["relations"]:
        # Relations can carry wrappers between schema versions; accept only explicit plans.
        if "locals" not in base:
            continue
        row = copy.deepcopy(base)
        row["terminal_guards"] = []
        row["output_value"] = row.get("target_value") if row["type"] == "type1" else None
        if row["type"] == "type2":
            row["output_mask16"] = row["target_output_mask"]
        row["lookup_mode"] = "exact"
        row["kind"] = "type1" if row.get("type") == "type1" else "type2"
        if row.get("type") not in ("type1", "type2"):
            raise ValueError("unexpected third relation type")
        row["verification_weight"] = exact_weights(row)
        row["valid_matching"] = bool(
            row["verification_weight"]["nondegenerate"] and row["union"] <= 20
        )
        row["scope"] = (
            "A-only selected coordinates; complete prior P_S; representative local-domain synthesis; feasible upper bound, not a global optimum"
        )
        allrows.append(row)
    # First output guard branches from its actual algebra, not from hand-selected relations.
    # y0=U0+U1+U2+U3+U1*(U0+U2+U4).
    for guard, J in ((0, 13), (1, 24)):
        sol = data["shared_solutions"][str(J)]
        plans = [sol["uncapped_n0_baseline"]] + [p for p in sol["by_n_budget"] if "locals" in p]
        for plan in plans:
            if plan["n_actual"] + 1 > 8:
                continue
            for value in (0, 1):
                row = copy.deepcopy(plan)
                row.update(
                    type="type1",
                    kind="type1",
                    output_value=value,
                    required_lane_mask=J,
                    original_input_predicate_truth_mask32=sum(
                        (1 << u) for u in range(32) if (ps(u) & 1) == value
                    ),
                    input_predicate_truth_mask32=sum(
                        (1 << u)
                        for u in range(32)
                        if (
                            guard
                            ^ (sum((u >> i) & 1 for i in ([0, 2, 3] if guard == 0 else [3, 4])) & 1)
                        )
                        == value
                    ),
                    terminal_guards=[{"lanes": [1], "rhs": guard, "bits": [["U", 1]]}],
                    simplified_function={
                        "lane_mask": J,
                        "constant": guard,
                        "xor_lanes": [0, 2, 3] if guard == 0 else [3, 4],
                    },
                    target_output_mask=1 << value,
                    target_value=value,
                    output_cardinality=1,
                    B=[value],
                    shared_solution_J=J,
                    input_predicate_support_mask5=J,
                    n_actual=plan["n_actual"] + 1,
                    union=plan["union"] + 1,
                    n_budget=plan.get("n_budget", 0) + 1,
                    feasible_under_union_cap=(plan["union"] + 1 <= 20),
                    lookup_mode="exact",
                    scope="Exact under terminal guard; A-only selected coordinates; representative synthesis upper bound",
                    lookup_rule="Read each local certificate, XOR required S lane contributions to U_J; apply the displayed guarded affine formula and test equality to output_value",
                )
                for u in range(32):
                    if ((u >> 1) & 1) == guard:
                        assert (ps(u) & 1) == (
                            guard
                            ^ (
                                sum((u >> i) & 1 for i in row["simplified_function"]["xor_lanes"])
                                & 1
                            )
                        )
                row["verification_weight"] = exact_weights(row)
                row["valid_matching"] = bool(
                    row["verification_weight"]["nondegenerate"] and row["union"] <= 20
                )
                allrows.append(row)
    # Physical-witness identity dedupe (budgets are ceilings, not extra cost).
    bysig = {}
    for row in allrows:
        sig = json.dumps(
            [
                row["type"],
                row.get("output_value"),
                row.get("output_mask16"),
                row.get("terminal_guards", []),
                [
                    (p["z"], p["selected_A_mask5"], p["domain32"], p["conditions"])
                    for p in row["locals"]
                ],
            ],
            sort_keys=True,
        )
        if sig not in bysig:
            bysig[sig] = row
    rows = list(bysig.values())
    rows.sort(
        key=lambda r: (
            r["type"],
            r["n_actual"],
            r["k"],
            r["union"],
            r.get("output_mask16", 0),
            r.get("output_value", 0),
        )
    )
    for n, row in enumerate(rows, 1):
        row["id"] = f"R{n:04d}"
    rows = [r for r in rows if r["n_actual"] <= 5]
    valid = [r for r in rows if r["valid_matching"]]
    best = []
    for N in range(6):
        for typ in ("type1", "type2"):
            relevant = [r for r in valid if r["type"] == typ and r["n_actual"] <= N]
            if typ == "type2":
                # Output-set size is an essential tradeoff, not interchangeable gain.
                sizes = range(1, 16)  # Include nondyadic saved sets, e.g. cardinality 12.
            else:
                sizes = (1,)
            for size in sizes:
                pool = [
                    r for r in relevant if typ == "type1" or r["output_mask16"].bit_count() == size
                ]
                if pool:
                    b = min(pool, key=lambda r: (r["k"], r["union"], r["n_actual"], r["id"]))
                    best.append(
                        dict(
                            type=typ,
                            budget=N,
                            output_set_size=size,
                            relation=b["id"],
                            k=b["k"],
                            n=b["n_actual"],
                            union=b["union"],
                            p_target_given_aux_exact=b["verification_weight"][
                                "p_target_given_aux_exact"
                            ],
                        )
                    )
                else:
                    best.append(
                        dict(
                            type=typ,
                            budget=N,
                            output_set_size=size,
                            relation=None,
                            status="no verified nondegenerate witness under representative search and union cap",
                        )
                    )
    out = {
        "types": {
            "type1": "value relation of the first output bit",
            "type2": "space constraint of the last four output bits",
        },
        "definitions": {
            "n": "number of actual listed auxiliary equations; terminal guard included",
            "k": "selected A bits only",
            "union": "selected A BitRefs union all auxiliary layer-tagged BitRefs",
            "root_bits": 55,
            "cap": 20,
            "nmax": 5,
            "round_constants": "omitted, matching the established offline model",
            "lookup": "exact computed predicate, accepted keys are its 1-fiber, restricted to reachable keys",
        },
        "counts": {
            "candidates": len(rows),
            "valid_matching": len(valid),
            "degenerate_or_over_cap": len(rows) - len(valid),
        },
        "best_by_budget": best,
        "relations": valid,
    }
    out["executable_tests"] = test_executable_relations(valid)
    (HERE / "valid_relations.json").write_text(
        json.dumps(out, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    (HERE / "excluded_candidates.json").write_text(
        json.dumps([r for r in rows if not r["valid_matching"]], ensure_ascii=False, indent=2),
        encoding="utf-8",
    )
    (HERE / "overcap_relations.json").write_text(
        json.dumps(
            [
                r
                for r in rows
                if not r["valid_matching"] and r["verification_weight"]["nondegenerate"]
            ],
            ensure_ascii=False,
            indent=2,
        ),
        encoding="utf-8",
    )
    print(json.dumps(out["counts"]))
    for N in range(6):
        print(
            "N",
            N,
            [
                (r["type"], r["output_set_size"], r.get("k"), r.get("n"), r.get("union"))
                for r in best
                if r["budget"] == N
            ],
        )


if __name__ == "__main__":
    main()
