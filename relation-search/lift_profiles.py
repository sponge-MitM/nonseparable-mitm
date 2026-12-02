#!/usr/bin/env python3
"""Representative upper-bound lift through a COMPLETE previous Ascon P_S.
Only local_catalog.py/json are inputs. No old relations or sample conditions.
Run with Python -B to avoid creating a third-party __pycache__ directory.

The 420 syntactic atoms are XORs of one/two DISTINCT A/T/V/S bit refs = rhs.
An atom is an actual equation, never a GF(2) rank or a presumed bit cost.
Each semantic domain has one shortest-condition representative, ties broken
by condition-reference union size, union mask, sorted atom ids. Discarded
support labels and longer representations are NOT recovered: results are
valid representative-generator upper bounds, NOT global optima.
"""

from __future__ import annotations
import argparse
import json
import time
from collections import Counter
from pathlib import Path
import local_catalog as lc

HERE = Path(__file__).resolve().parent
RESULTS = HERE / "lift_results.json"
CACHE = HERE / "profile_cache.json"
FULL = (1 << 32) - 1
LAYERS = ("A", "T", "V", "S")
OFFSETS = ((19, 28), (61, 39), (1, 6), (10, 17), (7, 41))
LIMIT_N = 8
LIMIT_UNION = 20


def state(a):
    t = lc.prechi(a)
    tb = lc.bits(t)
    v = lc.pack(tb[j] ^ ((1 ^ tb[(j + 1) % 5]) * tb[(j + 2) % 5]) for j in range(5))
    return (a, t, v, lc.ps(a))


STATES = [state(a) for a in range(32)]
SBOX = [s[3] for s in STATES]


def bitrefs(mask):
    return [[LAYERS[i // 5], i % 5] for i in range(20) if mask >> i & 1]


def atoms():
    rows = []
    refs = [(i,) for i in range(20)] + [(i, j) for i in range(20) for j in range(i + 1, 20)]
    for support in refs:
        for rhs in (0, 1):
            truth = sum(
                1 << a
                for a in range(32)
                if (sum((STATES[a][r // 5] >> (r % 5)) & 1 for r in support) & 1) == rhs
            )
            rows.append((truth, sum(1 << i for i in support), rhs))
    assert len(rows) == 420
    assert len(set(row[0] for row in rows) - {0, FULL}) == 228
    return rows


ATOMS = atoms()


def enumerate_domains():
    # Store (shortest n, condition union mask, sorted syntactic atom ids).
    all_domains = {FULL: (0, 0, ())}
    frontier = {FULL: (0, ())}
    levels = [1]
    for depth in range(1, LIMIT_N + 1):
        following = {}
        for domain, (support, condition_ids) in frontier.items():
            for atom_id, (truth, atom_support, _) in enumerate(ATOMS):
                child = domain & truth
                if not child or child in all_domains:
                    continue
                new_union = support | atom_support
                old = following.get(child)
                if old is not None:
                    count, old_union, old_ids = old
                    new_count = new_union.bit_count()
                    if (new_count, new_union) > (count, old_union):
                        continue
                else:
                    new_count = new_union.bit_count()
                new_ids = tuple(sorted((*condition_ids, atom_id)))
                candidate = (new_count, new_union, new_ids)
                if old is None or candidate < old:
                    following[child] = candidate
        levels.append(len(following))
        print(
            "domain BFS",
            depth,
            len(following),
            "total",
            len(all_domains) + len(following),
            flush=True,
        )
        for domain, (_, support, ids) in following.items():
            all_domains[domain] = (depth, support, ids)
        frontier = {domain: (support, ids) for domain, (_, support, ids) in following.items()}
        if not frontier:
            break
    assert levels[:7] == [1, 228, 16282, 159693, 37225, 1518, 8], levels
    assert len(all_domains) == 214955
    return all_domains, levels


def recoverable_masks(domain):
    """For every K subset A, return all S lanes constant on each D/K fiber.
    Conflicting pairs at A-difference d matter iff d & K == 0. OR-zeta
    over d evaluates all 32 K exactly, not a statistical fiber test.
    """
    assignments = [a for a in range(32) if domain >> a & 1]
    bad = [0] * 32
    for i, a in enumerate(assignments):
        sa = SBOX[a]
        for b in assignments[i + 1 :]:
            bad[a ^ b] |= sa ^ SBOX[b]
    for j in range(5):
        bit = 1 << j
        for m in range(32):
            if m & bit:
                bad[m] |= bad[m ^ bit]
    return [31 ^ bad[31 ^ selected] for selected in range(32)]


def requirement_masks(catalog):
    js = {row[5] for row in catalog["types"]["type2"]["candidates"]}
    js.update((13, 24, 31))
    js.update(1 << i for i in range(5))
    return sorted(js)


def build_profiles(domains, requirements):
    # (required J, actual n, selected k) -> minimum-union representative.
    best = {}
    recoverable_records = []
    required_by_recoverable = {r: [j for j in requirements if r & j == j] for r in range(32)}
    for serial, (domain, (n, condition_union, ids)) in enumerate(domains.items()):
        recoverable = recoverable_masks(domain)
        packed_r = sum(r << (5 * k) for k, r in enumerate(recoverable))
        recoverable_records.append([domain, format(packed_r, "040x")])
        for selected, r in enumerate(recoverable):
            if not r:
                continue
            k = selected.bit_count()
            union = (condition_union | selected).bit_count()
            for j in required_by_recoverable[r]:
                key = (j, n, k)
                candidate = (union, domain, selected, r)
                if key not in best or candidate < best[key]:
                    best[key] = candidate
        if serial and serial % 50000 == 0:
            print("fiber profiles", serial, "/", len(domains), flush=True)
    profiles = {}
    for (j, n, k), (union, domain, selected, r) in sorted(best.items()):
        cond_union = domains[domain][1]
        ids = domains[domain][2]
        assert n == len(ids)
        profile = {
            "required_lane_mask": j,
            "reconstructible_lane_mask": r,
            "n": n,
            "k": k,
            "union": union,
            "domain32": domain,
            "selected_A_mask5": selected,
            "condition_union_mask20": cond_union,
            "condition_atom_ids": list(ids),
        }
        profiles.setdefault(str(j), []).append(profile)
    return profiles, recoverable_records


def equation(atom_id):
    _, support, rhs = ATOMS[atom_id]
    return {"atom_id": atom_id, "bits": bitrefs(support), "rhs": rhs}


def local_certificate(profile, z):
    j = profile["required_lane_mask"]
    selected = profile["selected_A_mask5"]
    domain = profile["domain32"]
    table = {}
    for a in range(32):
        if domain >> a & 1:
            key = a & selected
            vals = {
                str(i): (SBOX[a] >> i) & 1
                for i in range(5)
                if profile["reconstructible_lane_mask"] >> i & 1
            }
            assert key not in table or table[key] == vals
            table[key] = vals
    return {
        "z": z,
        "required_lanes": [i for i in range(5) if j >> i & 1],
        "required_lane_mask": j,
        "reconstructible_lane_mask": profile["reconstructible_lane_mask"],
        "domain32": domain,
        "n": profile["n"],
        "k": profile["k"],
        "union": profile["union"],
        "conditions": [equation(atom_id) for atom_id in profile["condition_atom_ids"]],
        "selected_A": [i for i in range(5) if selected >> i & 1],
        "selected_A_mask5": selected,
        "table_key_encoding": "integer A & selected_A_mask5 (not compressed)",
        "table": [{"key": key, "values": values} for key, values in sorted(table.items())],
    }


def slice_requirements(j):
    required = {0: j}
    for lane, (r, s) in enumerate(OFFSETS):
        if j >> lane & 1:
            for z in (r, s):
                required[z % 64] = required.get(z % 64, 0) | (1 << lane)
    return sorted(required.items())


def compose(j, profiles):
    slices = slice_requirements(j)
    # DP exact actual (n,k) -> minimum union; selections are profile indices.
    dp = {(0, 0): (0, ())}
    for z, required in slices:
        choices = profiles[str(required)]
        following = {}
        for (n0, k0), (u0, picked) in dp.items():
            for index, profile in enumerate(choices):
                n = n0 + profile["n"]
                u = u0 + profile["union"]
                if n > LIMIT_N or u > LIMIT_UNION:
                    continue
                k = k0 + profile["k"]
                key = (n, k)
                candidate = (u, (*picked, index))
                if key not in following or candidate < following[key]:
                    following[key] = candidate
        dp = following
    budgets = []
    for budget in range(LIMIT_N + 1):
        feasible = [(k, u, n, picked) for (n, k), (u, picked) in dp.items() if n <= budget]
        if not feasible:
            budgets.append({"n_budget": budget, "feasible_under_union_cap": False})
            continue
        k, union, n, picked = min(feasible)
        locals_ = [
            local_certificate(profiles[str(required)][index], z)
            for (z, required), index in zip(slices, picked)
        ]
        budgets.append(
            {
                "n_budget": budget,
                "feasible_under_union_cap": True,
                "n_actual": n,
                "k": k,
                "union": union,
                "locals": locals_,
            }
        )
    baseline_locals = []
    for z, required in slices:
        baseline = min(
            (p for p in profiles[str(required)] if p["n"] == 0),
            key=lambda p: (p["k"], p["union"], p["selected_A_mask5"]),
        )
        baseline_locals.append(local_certificate(baseline, z))
    baseline = {
        "n_budget": 0,
        "n_actual": 0,
        "k": sum(p["k"] for p in baseline_locals),
        "union": sum(p["union"] for p in baseline_locals),
        "locals": baseline_locals,
    }
    baseline["feasible_under_union_cap"] = baseline["union"] <= LIMIT_UNION
    baseline["uncapped_baseline"] = True
    assert j != 31 or baseline["k"] == 51, baseline
    return {
        "required_lane_mask": j,
        "active_slice_count": len(slices),
        "slice_requirements": [{"z": z, "lane_mask": r} for z, r in slices],
        "uncapped_n0_baseline": baseline,
        "by_n_budget": budgets,
        "frontier_semantics": "One minimum-union representative per exact (n,k), not target-validated until relation_nondegeneracy",
        "compact_frontier": [
            {"n_actual": n, "k": k, "union": u, "local_profile_indices": list(picked)}
            for (n, k), (u, picked) in sorted(dp.items())
        ],
    }


def representatives(catalog):
    selected = []
    seen = set()
    for row in catalog["types"]["type2"]["candidates"]:
        b, size, _, _, truth, j, anf, *_ = row
        if j != 31 or (j, size) not in seen:
            selected.append((b, size, truth, j, anf))
            seen.add((j, size))
    assert sum(j != 31 for _, _, _, j, _ in selected) == 54
    assert sum(j == 31 for _, _, _, j, _ in selected) == 15
    return selected


def reachable_u_mask(plan, j):
    """Exact image of all independent nonempty local domains after diffusion.
    Remote slices are lane-disjoint for the specified offsets, hence their
    possible parity contribution is a Cartesian product of per-lane sets.
    The central S_J vector keeps all cross-lane correlation intact.
    """
    locals_by_z = {c["z"]: c for c in plan["locals"]}
    central = locals_by_z[0]
    reachable = {SBOX[a] & j for a in range(32) if central["domain32"] >> a & 1}
    for lane in range(5):
        if not (j >> lane & 1):
            continue
        for z in OFFSETS[lane]:
            cert = locals_by_z[z]
            values = {(SBOX[a] >> lane) & 1 for a in range(32) if cert["domain32"] >> a & 1}
            reachable = {u ^ (value << lane) for u in reachable for value in values}
    return sum(1 << u for u in reachable)


def eval_relation(relation, assignments_by_z):
    """Evaluate explicit saved lookup witness. Keys z may be int or string.
    Reject assignments outside conditions' exact domain. Return computed
    membership, not a claim that the auxiliary conditions force membership.
    """
    recovered = {}
    for cert in relation["locals"]:
        z = cert["z"]
        a = assignments_by_z[z] if z in assignments_by_z else assignments_by_z[str(z)]
        if not isinstance(a, int) or not 0 <= a < 32 or not (cert["domain32"] >> a & 1):
            raise ValueError("A assignment violates local domain at slice " + str(z))
        key = a & cert["selected_A_mask5"]
        row = next(row["values"] for row in cert["table"] if row["key"] == key)
        recovered[z] = row
    j = relation["input_predicate_support_mask5"]
    u = 0
    for lane in range(5):
        if j >> lane & 1:
            bit = recovered[0][str(lane)]
            for z in OFFSETS[lane]:
                bit ^= recovered[z][str(lane)]
            u |= bit << lane
    y = lc.ps(u)
    membership = (
        int((y & 1) == relation["target_value"])
        if relation["type"] == "type1"
        else ((relation["target_output_mask"] >> (y >> 1)) & 1)
    )
    assert membership == ((relation["input_predicate_truth_mask32"] >> u) & 1)
    return {
        "reconstructed_U_selected_lanes": u,
        "completed_U": u,
        "completion_note": "U outside exact predicate support is zero-completed; reported full P_S is for this completion, membership is exact for the actual U",
        "completed_PS_output5": y,
        "predicate": membership,
    }


def relation_nondegeneracy(target, plan):
    j = target["input_predicate_support_mask5"]
    reachable = reachable_u_mask(plan, j)
    truth = target["input_predicate_truth_mask32"]
    weights = ((reachable & (FULL ^ truth)).bit_count(), (reachable & truth).bit_count())
    return {
        "reachable_U_mask32": reachable,
        "reachable_U_count": reachable.bit_count(),
        "predicate_reachable_values": [v for v, count in enumerate(weights) if count],
        "predicate_distinct_U_counts": list(weights),
        "nondegenerate": all(weights),
        "probability_caution": "Distinct-U counts are NOT probability masses; no conditional probability or independent-guard probability asserted",
    }


def materialize_frontier(solution, entry, profiles, budget):
    return {
        "n_budget": budget,
        "n_actual": entry["n_actual"],
        "k": entry["k"],
        "union": entry["union"],
        "feasible_under_union_cap": True,
        "locals": [
            local_certificate(profiles[str(req["lane_mask"])][index], req["z"])
            for req, index in zip(solution["slice_requirements"], entry["local_profile_indices"])
        ],
    }


def make_relations(catalog, solutions, profiles):
    relations = []
    excluded = []
    rule = {
        "reconstruct": "Read each local table on selected A bits, then U_i=S_i(0)^S_i(r_i)^S_i(s_i) for i in J",
        "evaluate": "Set unspecified U coordinates to zero; apply COMPLETE P_S(U); test target output membership. Exact support J makes unspecified coordinates irrelevant.",
        "meaning": "Under all local conditions the target membership is DECIDABLE from selected A bits; target membership is not asserted automatically. To enforce B, additionally require the computed predicate to equal 1.",
        "condition_cost": "n counts actual listed local affine equations only, not target membership; no rank replacement or automatic equation-to-bit accounting",
    }
    targets = []
    for value in (0, 1):
        truth = catalog["types"]["type1"]["predicates"][value]["coordinates"]["x"]["truth_mask32"]
        targets.append(
            {
                "type": "type1",
                "target_output_mask": 1 << value,
                "B": [value],
                "input_predicate_truth_mask32": truth,
                "input_predicate_support_mask5": 31,
                "target_value": value,
                "output_cardinality": 1,
                "output_category": "single_bit_value",
                "codimension_exact": "log2(2/1)",
            }
        )
    for b, size, truth, j, anf in representatives(catalog):
        targets.append(
            {
                "type": "type2",
                "target_output_mask": b,
                "B": [v for v in range(16) if b >> v & 1],
                "output_cardinality": size,
                "output_category": (
                    "size_" + str(size) if size in (1, 2, 4, 8) else "non_dyadic_size_" + str(size)
                ),
                "codimension_exact": "log2(16/" + str(size) + ")",
                "input_predicate_truth_mask32": truth,
                "input_predicate_support_mask5": j,
                "input_predicate_anf_coeff_mask32": anf,
            }
        )
    for target in targets:
        j = target["input_predicate_support_mask5"]
        solution = solutions[str(j)]
        plans = [solution["uncapped_n0_baseline"]]
        for budget in range(LIMIT_N + 1):
            frontier = sorted(
                (e for e in solution["compact_frontier"] if e["n_actual"] <= budget),
                key=lambda e: (e["k"], e["union"], e["n_actual"], e["local_profile_indices"]),
            )
            for entry in frontier:
                plan = materialize_frontier(solution, entry, profiles, budget)
                nd = relation_nondegeneracy(target, plan)
                if nd["nondegenerate"]:
                    plans.append(plan)
                    break
                excluded.append(
                    {
                        "type": target["type"],
                        "target_output_mask": target["target_output_mask"],
                        "n_budget": budget,
                        "k": plan["k"],
                        "union": plan["union"],
                        **nd,
                    }
                )
        for plan in plans:
            if not plan["feasible_under_union_cap"] and not plan.get("uncapped_baseline"):
                continue
            nd = relation_nondegeneracy(target, plan)
            if not nd["nondegenerate"]:
                excluded.append(
                    {
                        "type": target["type"],
                        "target_output_mask": target["target_output_mask"],
                        "n_budget": plan["n_budget"],
                        "k": plan["k"],
                        "union": plan["union"],
                        **nd,
                    }
                )
                continue
            relations.append({**target, **plan, **nd, "shared_solution_J": j, "output_rule": rule})
    return targets, relations, excluded


def verify_local(cert):
    domain = FULL
    support = 0
    for condition in cert["conditions"]:
        atom_id = condition["atom_id"]
        assert condition == equation(atom_id)
        domain &= ATOMS[atom_id][0]
        support |= ATOMS[atom_id][1]
    assert domain and domain == cert["domain32"]
    selected = sum(1 << i for i in cert["selected_A"])
    assert selected == cert["selected_A_mask5"]
    assert cert["n"] == len(cert["conditions"])
    assert cert["k"] == selected.bit_count()
    assert cert["union"] == (support | selected).bit_count()
    assert cert["reconstructible_lane_mask"] == recoverable_masks(domain)[selected]
    table = {row["key"]: row["values"] for row in cert["table"]}
    assert set(table) == {a & selected for a in range(32) if domain >> a & 1}
    for a in range(32):
        if domain >> a & 1:
            for lane in range(5):
                if not (cert["reconstructible_lane_mask"] >> lane & 1):
                    continue
                assert table[a & selected][str(lane)] == ((SBOX[a] >> lane) & 1)
    return domain.bit_count()


def self_test(result, profiles, domains):
    lc.self_test()
    supports = [
        lc.support_truth(sum(((SBOX[a] >> lane) & 1) << a for a in range(32))) for lane in range(5)
    ]
    assert tuple(s.bit_count() for s in supports) == (5, 5, 4, 5, 4)
    assert len(ATOMS) == 420 and len(set(a[0] for a in ATOMS) - {0, FULL}) == 228
    assert len(domains) == 214955
    # Independently compare pair-conflict fibers with explicit grouping on a
    # deterministic cross-section spanning every BFS depth and domain size.
    samples = {}
    for d, (n, _, _) in domains.items():
        samples.setdefault((n, d.bit_count()), d)
    for d in samples.values():
        calculated = recoverable_masks(d)
        for k in range(32):
            r = 31
            seen = {}
            for a in range(32):
                if d >> a & 1:
                    key = a & k
                    if key in seen:
                        r &= 31 ^ (seen[key] ^ SBOX[a])
                    else:
                        seen[key] = SBOX[a]
            assert calculated[k] == r
    local_count = 0
    for solution in result["shared_solutions"].values():
        for plan in [solution["uncapped_n0_baseline"], *solution["by_n_budget"]]:
            if "locals" not in plan:
                continue
            assert plan["n_actual"] == sum(c["n"] for c in plan["locals"])
            assert plan["n_actual"] <= plan["n_budget"]
            assert plan["k"] == sum(c["k"] for c in plan["locals"])
            assert plan["union"] == sum(c["union"] for c in plan["locals"])
            assert len({c["z"] for c in plan["locals"]}) == len(plan["locals"])
            if not plan.get("uncapped_baseline"):
                assert plan["union"] <= LIMIT_UNION
            for cert in plan["locals"]:
                verify_local(cert)
                local_count += 1
            # Full-product verification reduces compositionally: each recovered
            # lane has been checked for every local input in its nonempty domain.
            locals_by_z = {c["z"]: c for c in plan["locals"]}
            for lane in range(5):
                if solution["required_lane_mask"] >> lane & 1:
                    assert all(
                        lane in locals_by_z[z]["required_lanes"] for z in (0, *OFFSETS[lane])
                    )
    for target in result["targets"]:
        j = target["input_predicate_support_mask5"]
        truth = target["input_predicate_truth_mask32"]
        assert lc.support_truth(truth) == j
        for u in range(32):
            y = lc.ps(u)
            value = (
                int((y & 1) == target["target_value"])
                if target["type"] == "type1"
                else ((target["target_output_mask"] >> (y >> 1)) & 1)
            )
            assert ((truth >> u) & 1) == value
            assert ((truth >> (u & j)) & 1) == value
    for relation in result["relations"]:
        assert relation_nondegeneracy(relation, relation)["predicate_reachable_values"] == [0, 1]
        choices = {
            c["z"]: [a for a in range(32) if c["domain32"] >> a & 1] for c in relation["locals"]
        }
        for sample in range(32):
            assignments = {z: aa[(sample * (2 * z + 1) + z) % len(aa)] for z, aa in choices.items()}
            evaluated = eval_relation(relation, assignments)
            actual_u = 0
            for lane in range(5):
                value = SBOX[assignments[0]] >> lane & 1
                for z in OFFSETS[lane]:
                    if z in assignments:
                        value ^= SBOX[assignments[z]] >> lane & 1
                actual_u |= value << lane
            assert evaluated["predicate"] == (
                (relation["input_predicate_truth_mask32"] >> actual_u) & 1
            )
    assert len(result["targets"]) == 71
    assert result["shared_solutions"]["31"]["uncapped_n0_baseline"]["k"] == 51
    return {
        "complete_ps_32_input_self_test": True,
        "output_lane_support_sizes": [s.bit_count() for s in supports],
        "nonempty_domains": len(domains),
        "atom_count": 420,
        "unique_atom_domains_including_constants": 230,
        "unique_nontrivial_atom_domains": 228,
        "explicit_fiber_sample_domains": len(samples),
        "explicit_fiber_sample_K_checks": len(samples) * 32,
        "all_saved_local_certificates_exhaustively_checked": local_count,
        "target_membership_and_support_checks": 71 * 32,
        "compositional_full_product_certificate": True,
        "all_retained_relations_both_g_values_exact": True,
        "explicit_composition_sample_checks": 32 * len(result["relations"]),
        "rank_never_substituted_for_equation_count": True,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--check",
        action="store_true",
        help="verify regenerated results equal saved JSON; do not write",
    )
    args = parser.parse_args()
    started = time.perf_counter()
    with (HERE / "local_catalog.json").open(encoding="utf-8") as f:
        catalog = json.load(f)
    lc.self_test()
    domains, levels = enumerate_domains()
    print("domain enumeration seconds", round(time.perf_counter() - started, 3), flush=True)
    requirements = requirement_masks(catalog)
    profiles, recoverable_records = build_profiles(domains, requirements)
    print("profiles complete seconds", round(time.perf_counter() - started, 3), flush=True)
    target_js = sorted({13, 24, 31, *(row[5] for row in catalog["types"]["type2"]["candidates"])})
    solutions = {str(j): compose(j, profiles) for j in target_js}
    targets, relations, excluded = make_relations(catalog, solutions, profiles)
    result = {
        "schema_version": 1,
        "claim": "Valid certified upper bounds INSIDE the declared representative-domain / local-lookup / slice-additive synthesis architecture; NOT global optimality or an exhaustive attack catalog.",
        "source_inputs_only": ["local_catalog.py", "local_catalog.json"],
        "layers": {
            "A": "previous P_S input 5bit",
            "T": "previous P_S prechi coordinates",
            "V": "previous P_S chi output",
            "S": "previous COMPLETE P_S output",
        },
        "coordinate_convention": "lane bit i has integer weight 2**i; every local domain truth-mask bit a denotes full A assignment a",
        "diffusion": {
            "offsets": [list(o) for o in OFFSETS],
            "formula": "U_i=S_i(z0)^S_i((z0+r_i)%64)^S_i((z0+s_i)%64)",
            "z0": 0,
        },
        "cost_model": {
            "n": "actual number of listed affine equations across distinct slices",
            "k": "selected A bit references across distinct slices",
            "union": "per slice union of selected A refs and condition-read layer-tagged A/T/V/S refs; then sum over slices",
            "n_budget": 8,
            "union_cap": 20,
            "objective": "minimize (selected k, union, actual n, deterministic choices) at each budget n<=b",
            "no_condition_to_bit_conversion": True,
        },
        "search": {
            "atom_count_with_synonyms": 420,
            "unique_atom_domains_including_constants": 230,
            "unique_nontrivial_atom_domains": 228,
            "domain_count": len(domains),
            "new_domains_by_shortest_n": levels,
            "all_semantic_domains_reached": True,
            "one_representation_per_domain": True,
            "representative_tie_break": [
                "shortest n",
                "condition union cardinality",
                "condition union mask20",
                "sorted atom ids",
            ],
            "not_retained": "all alternative support labels and longer equation representations for the same domain",
            "representative_limitation": "Choosing one predecessor support label can discard representations with better later union overlap; no global minimal-union claim",
        },
        "coverage": {
            "all_type2_low_support_masks": 54,
            "full_support_size_representatives": 15,
            "type2_total_representatives": 69,
            "type1_values": 2,
            "shared_J_count": len(target_js),
            "local_requirement_masks": requirements,
            "unsaved_full_support_masks_share_J31_solver": True,
        },
        "targets": targets,
        "shared_solutions": solutions,
        "relations": relations,
        "excluded_degenerate_candidates": excluded,
        "nondegeneracy_search_limitation": "The retained DP frontier (one minimum-union representative per exact n,k) is scanned in cost order, filtering exactly for g having both values. Alternative representations and image labels discarded by domain/profile/DP compression are not recovered: this is not a global best-nondegenerate claim.",
        "guarded_profile_interface": {
            "type": "type1",
            "required_masks": [13, 24],
            "U1_guard_0": {"remaining_b0": "U0^U2^U3", "J": 13},
            "U1_guard_1": {"remaining_b0": "1^U3^U4", "J": 24},
            "guard_cost": "Caller must add actual terminal guard equation n+1 and union of its layer-tagged BitRef; it couples slices and must be jointly verified, NOT independent probability",
        },
    }
    result["validation"] = self_test(result, profiles, domains)
    if args.check:
        with RESULTS.open(encoding="utf-8") as f:
            assert result == json.load(f), "saved lift_results.json differs from exact regeneration"
        print("PASS regenerated lift_results.json exact comparison", flush=True)
    else:
        with RESULTS.open("w", encoding="utf-8", newline="\n") as f:
            json.dump(result, f, separators=(",", ":"), allow_nan=False)
            f.write("\n")
        cache = {
            "schema_version": 1,
            "claim": result["claim"],
            "atom_count": len(ATOMS),
            "atoms_columns": ["truth_mask32", "support_mask20", "rhs"],
            "atoms": ATOMS,
            "domain_columns": ["domain32", "shortest_n", "condition_union_mask20", "atom_ids"],
            "domains": [[d, n, u, list(ids)] for d, (n, u, ids) in sorted(domains.items())],
            "local_profiles": profiles,
            "domain_K_recoverability_columns": ["domain32", "R_by_K_packed_hex160"],
            "domain_K_recoverability": recoverable_records,
            "recoverability_encoding": "hex encodes sum(R[K] << (5*K) for K=0..31); all exact K->S_R lookup rows expand as {key:a&K, values:SBOX[a]&R[K]} for a in domain, deduplicated by key",
            "A_to_S": SBOX,
            "validation": result["validation"],
        }
        with CACHE.open("w", encoding="utf-8", newline="\n") as f:
            json.dump(cache, f, separators=(",", ":"), allow_nan=False)
            f.write("\n")
    for j in target_js:
        solution = solutions[str(j)]
        print(
            "J",
            j,
            "baseline",
            solution["uncapped_n0_baseline"]["k"],
            "budget[k,union,n]",
            [
                (p["k"], p["union"], p["n_actual"]) if p["feasible_under_union_cap"] else None
                for p in solution["by_n_budget"]
            ],
            flush=True,
        )
    print("relations", len(relations), "validation", result["validation"], flush=True)
    print("elapsed_seconds", round(time.perf_counter() - started, 3), flush=True)


if __name__ == "__main__":
    main()
