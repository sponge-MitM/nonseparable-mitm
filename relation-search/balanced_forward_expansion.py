"""Preceding P_L + FULL preceding P_S expansion of condition-first targets.
F_aux remains the historical420 atom language, but EVERY selected atom must
halve its current local root domain. Root slices are independent, hence this
certifies root counts2^(55-n). This NEVER predicts distinct target-input support.
One physical atom label per semantic domain, image-aware local/DP Pareto,
selected A-only lookups: feasible witnesses, not globally complete/optimal.
"""

from pathlib import Path
import argparse, collections, json, time
import lift_profiles as lp
import seed_expansion as se
import local_catalog as lc

FULL = (1 << 32) - 1
MAX_N = 5


def domains():
    allD = {FULL: (0, 0, ())}
    front = {FULL: (0, ())}
    levels = [1]
    for n in range(1, 6):
        nex = {}
        for D, (union, ids) in front.items():
            for aid, (M, support, rhs) in enumerate(lp.ATOMS):
                C = D & M
                if C.bit_count() * 2 != D.bit_count():
                    continue
                u = union | support
                path = ids + (aid,)
                candidate = (u.bit_count(), u, path)
                old = nex.get(C)
                if old is None or candidate < (old[0].bit_count(), old[0], old[1]):
                    nex[C] = (u, path)
        levels.append(len(nex))
        allD.update({D: (n, u, ids) for D, (u, ids) in nex.items()})
        front = nex
    print("balanced auxiliary domain levels", levels, flush=True)
    return allD, levels


def build_cache():
    D, levels = domains()
    records = []
    for domain, (n, u, ids) in D.items():
        rec = lp.recoverable_masks(domain)
        packed = sum(v << (5 * k) for k, v in enumerate(rec))
        records.append([domain, hex(packed)])
    return {
        "domains": [[d, n, u, list(ids)] for d, (n, u, ids) in D.items()],
        "domain_K_recoverability": records,
        "balanced_levels": levels,
    }


def actual_input_output(row, B):
    from cardinality_filter import from_witness, PS

    R = from_witness(row)
    X = {u for u in R if B >> (PS[u] >> 1) & 1}
    Y = {PS[u] >> 1 for u in X}
    return {
        "reachable_target_input_mask32": sum(1 << u for u in R),
        "accepted_target_input_mask32": sum(1 << u for u in X),
        "actual_output_mask16": sum(1 << v for v in Y),
        "input_count": len(X),
        "output_count": len(Y),
        "passes_exact_half": bool(X and len(X) == 2 * len(Y)),
    }


def generate(catalog):
    cache = build_cache()
    targets = catalog["relations"]
    js = sorted({r["selected_x_mask5"] for r in targets})
    requirements = sorted(set(js) | {1 << i for j in js for i in range(5) if j >> i & 1})
    pool = se.profiles(cache, requirements)
    dp = {j: se.compose(j, pool) for j in js}
    rows = []
    coverage = []
    for target in targets:
        B = target["actual_output_mask16"]
        truth = target["input_domain32"]
        j = target["selected_x_mask5"]
        ids = []
        for n in range(6):
            options = []
            for (nn, img), bucket in dp[j].items():
                if nn != n or not (img & truth and img & (FULL ^ truth)):
                    continue
                for k, u, picked in bucket:
                    if u <= 32:
                        options.append((k, u, picked))
            # Scan actual full target support: partial-J image alone is not a cardinality.
            best = None
            for k, u, picked in sorted(options):
                r = se.make_row(target["id"], B, n, k, u, picked, pool)
                c = actual_input_output(r, B)
                if not c["passes_exact_half"]:
                    continue
                if not (r["verification_weight"]["nondegenerate"]):
                    continue
                assert int(r["verification_weight"]["aux_count"]) == 1 << (55 - n)
                assert r["n_actual"] == n and r["union"] <= 32
                r.update(
                    id=f"BF-{B:04x}-n{n}",
                    condition_first_target_id=target["id"],
                    target_matching_input_equations=target["matching_input_equations"],
                    target_q=target["q_matching_input_equations"],
                    target_prefix_input_counts=target["prefix_input_domain_sizes"],
                    actual_cardinality=c,
                    root_aux_domain_count_exact=str(1 << (55 - n)),
                    root_aux_halving_certified=True,
                    source="balanced_forward_expansion",
                )
                r["historical_cap20_feasible"] = r["union"] <= 20
                r["feasible_under_union_cap"] = True
                r["valid_matching"] = True
                r["active_physical_union_cap"] = 32
                best = r
                break
            if best is not None:
                rows.append(best)
                ids.append(best["id"])
        coverage.append(
            {
                "target_id": target["id"],
                "B_mask16": B,
                "target_q": target["q_matching_input_equations"],
                "expanded_ids": ids,
                "by_n": [
                    {
                        "n": n,
                        "found": any(r["n_actual"] == n and r["output_mask16"] == B for r in rows),
                    }
                    for n in range(6)
                ],
            }
        )
    print("balanced expansion witnesses", len(rows), flush=True)
    return {
        "scope": {
            "source_targets": "condition_first_catalog.json ONLY; no B combination enumeration",
            "auxiliary_condition_family": "historical420 atoms; each step exact halving in its local32-state root domain",
            "root_input_space": "11 independent complete5bit preceding P_S input slices,55 free bits",
            "count_space_separation": "2^(55-n) is ROOT assignment count; distinct target-input C and output Y computed separately",
            "caps": "n<=5, physical K union E<=32 single preceding window",
            "architecture": "selectedA-only local complete P_S lookup reconstruction of required S lanes, image-preserving DP; ONE best found per(target,n); NOT globally exhaustive physical implementations or optimality",
            "tie_break": "minimum k,then physical union,then local index sequence among retained profiles and exact cardinality passes",
        },
        "balanced_auxiliary_domain_levels": cache["balanced_levels"],
        "relations": rows,
        "coverage": coverage,
        "counts": dict(sorted(collections.Counter(r["n_actual"] for r in rows).items())),
    }


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--data", type=Path, required=True)
    a = p.parse_args()
    cat = json.loads((a.data / "condition_first_catalog.json").read_text(encoding="utf-8"))
    result = generate(cat)
    (a.data / "balanced_forward_expansion.json").write_text(
        json.dumps(result, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    print(json.dumps(result["counts"]))


if __name__ == "__main__":
    main()
