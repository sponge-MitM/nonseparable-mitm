"""Actually propagate every supplied seed through P_L AND complete preceding P_S.
Uses all existing semantic domains, not the old 69-B representative selection.
Local/DP dominance preserves projected reachable images before target checks.
One historical physical condition label per domain remains a limitation. Exact
certificates, never search optimality, are the claimed deliverable.
"""

from pathlib import Path
import argparse, collections, copy, json, time
import local_catalog as lc
import lift_profiles as lp
from compose_relations import exact_weights

MAX_N = 5
SEEDS = [
    ("E1", 0xC3C3),
    ("E2", 0x3333),
    ("E3", 0x00FF),
    ("E4", 0x090C),
    ("E5", 0x0312),
    ("E6", 0x00C3),
    ("E7", 0x0101),
]


def load(p):
    return json.loads(p.read_text(encoding="utf-8"))


def image(domain, j):
    return sum(1 << s for s in {lp.SBOX[a] & j for a in range(32) if domain >> a & 1})


def indices(v):
    return [i for i in range(5) if v >> i & 1]


def xor_images(a, b):
    out = 0
    for u in range(32):
        if a >> u & 1:
            for v in range(32):
                if b >> v & 1:
                    out |= 1 << (u ^ v)
    return out


XOR_CACHE = {}


def xor_cached(a, b):
    key = (a, b)
    if key not in XOR_CACHE:
        XOR_CACHE[key] = xor_images(a, b)
    return XOR_CACHE[key]


def pareto_insert(group, key, candidate):
    """For identical n AND reachable image only, lower k/union dominates.
    All candidate slice domains are independent; this never merges unlike images.
    """
    k, u, *_ = candidate
    bucket = group.setdefault(key, [])
    if any(ok <= k and ou <= u for ok, ou, *_ in bucket):
        return
    group[key] = [r for r in bucket if not (k <= r[0] and u <= r[1])] + [candidate]


def profiles(cache, requirements):
    rec = {d: int(p, 16) for d, p in cache["domain_K_recoverability"]}
    best = {j: {} for j in requirements}
    count = 0
    for serial, (domain, n, cunion, ids) in enumerate(cache["domains"]):
        if n > MAX_N:
            continue
        rpacked = rec[domain]
        candidate_js = {j: image(domain, j) for j in requirements}
        for selected in range(32):
            r = (rpacked >> (5 * selected)) & 31
            if not r:
                continue
            k = selected.bit_count()
            u = (cunion | selected).bit_count()
            for j in requirements:
                if r & j != j:
                    continue
                # Materialize after local dominance, so discarded profiles cost no JSON.
                candidate = (k, u, domain, selected, r, cunion, tuple(ids))
                pareto_insert(best[j], (n, candidate_js[j]), candidate)
        count += 1
        if serial and serial % 50000 == 0:
            print("seed profiles domains", serial, flush=True)
    out = {}
    for j, groups in best.items():
        out[j] = []
        for (n, img), bucket in sorted(groups.items()):
            for k, u, d, K, r, cu, ids in bucket:
                out[j].append(
                    {
                        "required_lane_mask": j,
                        "reconstructible_lane_mask": r,
                        "n": n,
                        "k": k,
                        "union": u,
                        "domain32": d,
                        "selected_A_mask5": K,
                        "condition_union_mask20": cu,
                        "condition_atom_ids": list(ids),
                        "projected_image32": img,
                    }
                )
    print("seed image-preserving local profiles", {j: len(p) for j, p in out.items()}, flush=True)
    return out


def compose(j, pool):
    requirements = {0: j}
    for lane in indices(j):
        for z in lp.OFFSETS[lane]:
            requirements[z] = requirements.get(z, 0) | (1 << lane)
    slices = sorted(requirements.items())
    states = {(0, 1): [(0, 0, ())]}
    for z, required in slices:
        nxt = {}
        for (n, img), bucket in states.items():
            for pidx, p in enumerate(pool[required]):
                nn = n + p["n"]
                if nn > MAX_N:
                    continue
                ii = xor_cached(img, p["projected_image32"])
                for k, u, picked in bucket:
                    kk = k + p["k"]
                    uu = u + p["union"]
                    pareto_insert(nxt, (nn, ii), (kk, uu, picked + ((required, pidx, z),)))
        states = nxt
        print(
            "seed DP",
            j,
            z,
            "states",
            len(states),
            "labels",
            sum(map(len, states.values())),
            flush=True,
        )
    return states


def make_row(seed, b, n, k, u, picked, pool):
    truth = sum(((b >> (lc.ps(a) >> 1)) & 1) << a for a in range(32))
    J = lc.support_truth(truth)
    locals_ = [lp.local_certificate(pool[req][idx], z) for req, idx, z in picked]
    row = {
        "id": "",
        "seed_id": seed,
        "type": "type2",
        "target_output_mask": b,
        "output_mask16": b,
        "B": indices(b) if b < 32 else [i for i in range(16) if b >> i & 1],
        "output_cardinality": b.bit_count(),
        "input_predicate_truth_mask32": truth,
        "input_predicate_support_mask5": J,
        "input_predicate_anf_coeff_mask32": lc.anf_mask(truth),
        "n_budget": n,
        "n_actual": n,
        "k": k,
        "union": u,
        "feasible_under_union_cap": u <= 20,
        "shared_solution_J": J,
        "locals": locals_,
        "terminal_guards": [],
        "output_rule": {
            "reconstruct": "Every required S_i at slice0 and two lane offsets is evaluated by the saved COMPLETE P_S lookup; XOR yields u_J; evaluate the supplied seed predicate.",
            "meaning": "Local E only makes the predicate decidable. Accepting the matching predicate is not an additional auxiliary equation.",
        },
        "scope": "seed-targeted full preceding P_S, selected A only; projected-image-aware search over representative-domain library, no global-optimality claim",
    }
    row["B"] = [i for i in range(16) if b >> i & 1]
    row["verification_weight"] = exact_weights(row)
    row["valid_matching"] = bool(row["verification_weight"]["nondegenerate"] and u <= 20)
    return row


def signature(r):
    return json.dumps(
        [
            r["type"],
            r["output_mask16"],
            [(p["z"], p["selected_A_mask5"], p["domain32"], p["conditions"]) for p in r["locals"]],
            r.get("terminal_guards", []),
        ],
        sort_keys=True,
    )


def generate(cache, old):
    j_for = {
        b: lc.support_truth(sum(((b >> (lc.ps(a) >> 1)) & 1) << a for a in range(32)))
        for _, b in SEEDS
    }
    requirements = sorted(
        set(j_for.values()) | {1 << i for j in j_for.values() for i in indices(j)}
    )
    pool = profiles(cache, requirements)
    dp = {j: compose(j, pool) for j in sorted(set(j_for.values()))}
    old_signatures = {signature(r): r["id"] for r in old if r["type"] == "type2"}
    rows = []
    coverage = []
    seen = {}
    for seed, b in SEEDS:
        j = j_for[b]
        truth = sum(((b >> (lc.ps(a) >> 1)) & 1) << a for a in range(32))
        candidates = []
        for (n, img), bucket in dp[j].items():
            # The exact target sees only J; image support is projected into J.
            has0 = bool(img & (((1 << 32) - 1) ^ truth))
            has1 = bool(img & truth)
            if not (has0 and has1):
                continue
            for k, u, picked in bucket:
                candidates.append((n, k, u, picked, img))
        selected = []
        for n in range(MAX_N + 1):
            for cap in (None, 20):
                options = [x for x in candidates if x[0] == n and (cap is None or x[2] <= cap)]
                if options:
                    selected.append(min(options, key=lambda x: (x[1], x[2], x[3])))
        ids = []
        for n, k, u, picked, img in selected:
            row = make_row(seed, b, n, k, u, picked, pool)
            assert row["verification_weight"]["nondegenerate"]
            sig = signature(row)
            if sig not in seen:
                row["id"] = "X" + str(len(rows) + 1).zfill(4)
                row["existing_certificate_id"] = old_signatures.get(sig)
                row["new_physical_witness"] = sig not in old_signatures
                seen[sig] = row["id"]
                rows.append(row)
            ids.append(seen[sig])
        old_seed = [r for r in old if r["type"] == "type2" and r["output_mask16"] == b]
        cover = {
            "seed_id": seed,
            "B_mask16": b,
            "required_u_lanes": indices(j),
            "source_matching_equations_are_auxiliary": False,
            "direct_n0_k": j.bit_count(),
            "after_PL_n0_k_S_only": 3 * j.bit_count(),
            "after_full_PS_n0_k_A_only": min(
                r["k"] for r in rows if r["seed_id"] == seed and r["n_actual"] == 0
            ),
            "previous_n_le5_certificates": [
                {"id": r["id"], "n": r["n_actual"], "k": r["k"], "union": r["union"]}
                for r in old_seed
            ],
            "previous_seed_missing": not old_seed,
            "expanded_certificate_ids": sorted(set(ids)),
            "new_by_exact_n": [
                {
                    "n": n,
                    "best_known_k": min((x[1] for x in candidates if x[0] == n), default=None),
                    "best_known_cap20_k": min(
                        (x[1] for x in candidates if x[0] == n and x[2] <= 20), default=None
                    ),
                }
                for n in range(MAX_N + 1)
            ],
        }
        coverage.append(cover)
    return {
        "definitions": {
            "cap": 20,
            "nmax": MAX_N,
            "round_constants": "omitted; established offline full-P_S circuit",
            "selected": "A-only after complete preceding P_S",
            "target": "exact membership in seed B; matching equations not auxiliary",
        },
        "search_scope": {
            "domains": "existing full semantic-domain library; historical one physical label per domain",
            "dominance": "local and DP costs compared only with identical actual n and identical projected reachable S/u image",
            "cost_cap": "both unrestricted up to physical cone and cap20 reported; no hidden cap relaxation",
            "optimality": "certified witnesses in stated generator architecture, not global optimum",
        },
        "seed_coverage": coverage,
        "relations": rows,
        "counts": {
            "relations": len(rows),
            "new_physical_witnesses": sum(r["new_physical_witness"] for r in rows),
        },
    }


def verify(data):
    from verify_lifting import verify_lifting

    result = verify_lifting(data, enforce_caps=False)
    assert not result["degenerate_row_indices"]
    ids = {r["id"]: r for r in data["relations"]}
    assert len(ids) == len(data["relations"])
    assert data["counts"]["relations"] == len(ids)
    assert data["counts"]["new_physical_witnesses"] == sum(
        r["new_physical_witness"] for r in data["relations"]
    )
    for seed, b in SEEDS:
        cov = next(c for c in data["seed_coverage"] if c["seed_id"] == seed)
        rr = [ids[k] for k in cov["expanded_certificate_ids"]]
        assert {r["n_actual"] for r in rr} == set(range(MAX_N + 1))
        assert all(r["seed_id"] == seed and r["output_mask16"] == b for r in rr)
        assert all(r["k"] <= 55 and r["n_actual"] <= MAX_N for r in rr)
        for point in cov["new_by_exact_n"]:
            same = [r for r in rr if r["n_actual"] == point["n"]]
            assert point["best_known_k"] == min(r["k"] for r in same)
            assert point["best_known_cap20_k"] == min(
                (r["k"] for r in same if r["union"] <= 20), default=None
            )
        for r in rr:
            assert r["valid_matching"] == (r["union"] <= 20) and r["feasible_under_union_cap"] == (
                r["union"] <= 20
            )
    result["seed_ids"] = [s for s, b in SEEDS]
    result["new_physical_witnesses"] = sum(r["new_physical_witness"] for r in data["relations"])
    return result


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--cache", type=Path)
    p.add_argument("--verify", type=Path)
    p.add_argument("--data", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    a = p.parse_args()
    old = load(a.data / "valid_relations.json")["relations"] + load(
        a.data / "overcap_relations.json"
    )
    if not a.verify and a.cache is None:
        p.error("--cache is required for generation")
    result = load(a.verify) if a.verify else generate(load(a.cache), old)
    old_signatures = {signature(r): r["id"] for r in old if r["type"] == "type2"}
    for r in result["relations"]:
        assert r["new_physical_witness"] == (signature(r) not in old_signatures)
    if not a.verify:
        a.output.write_text(json.dumps(result, ensure_ascii=False, indent=2), encoding="utf-8")
    verification = verify(result)
    (a.output.parent / "seed_expansion_verification.json").write_text(
        json.dumps(verification, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    print(
        json.dumps(
            {"counts": result["counts"], "coverage": result["seed_coverage"]}, ensure_ascii=False
        ),
        flush=True,
    )


if __name__ == "__main__":
    main()
