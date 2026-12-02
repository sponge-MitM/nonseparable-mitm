# -*- coding: utf-8 -*-
"""Plug the set-matching relations found offline into the MitM Gurobi model.

Every relation in the library (relations_library.json) is a canonical template at position 0,
    where y = phi(x1..xk) once the conditional equation holds.
The bits involved are recorded as relative coordinates (layer, dz, x) with layer in {A, 1/3P_S, 2/3P_S, 3/3P_S, P_L};
A template shifted to the target position z0 lands on (z0 + dz) mod 64. Because P_S is position-wise and P_L is a cyclic convolution, one template covers 64 positions.

layer mapping (relation round 1 is the last modelled round NUM_ROUNDS-1 of the attack model):
    A     -> pl_state of the previous round (the input of the last round)
    T     -> temp_state_1 of the last round
    Y     -> temp_state_2 of the last round
    S     -> ps_state of the last round
    P_L   -> pl_state of the last round
target: one more S-box on the P_L output of the last round. The preimage takes bit 0; the collision takes the four quantities (u0, u1^u2, u3, u4).
Two-round relations (used by the 5-round attack) also involve bits of round 1 only, so the mapping is the same and only the target moves two rounds further.

modelling decisions:
  * one unmix variable per involved bit b (globally deduplicated): unmix <= 1 - b.ul + b.r + b.b
  * one activation variable a per (relation, position): a <= unmix_b for every involved bit b
  * acceleration.append(a * A_rel),condition_number.append(a * C_rel)
        preimage: A_rel = 1, C_rel = n
        collision: A_rel = 2, C_rel = (4 + n) - 2 = n + 2   (w = 4 + n, confirmed on 2026-09-26)
  * at most per_position_max relations act at each position (default 1; several relations at one position decide the same
    target bit, so a second one adds conditions without adding filtering).

usage (replace the empty matching block in an attack script):
    from base_MILP.matching_relations import add_matching_relations
    acceleration, condition_number, stats, per_pos = add_matching_relations(
        model, intermediate_states, final_state,
        goal='preimage', family='one_round', positions=range(64),
        lib_path=None)
"""

import json
from pathlib import Path
import gurobipy as gp
from gurobipy import GRB

LAYER_KEY = {"A": "A", "1/3P_S": "T", "2/3P_S": "Y", "3/3P_S": "S", "P_L": "P_L"}

PACKAGE_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_LIBRARY_PATH = PACKAGE_ROOT / "lib" / "relations_library_dedup.json"
_UNMIX_COUNTER = [0]


def load_library(
    path,
    goal,
    family="one_round",
    layers=None,
    max_k=None,
    front_only=False,
    per_point=None,
    max_n=None,
    min_n=None,
    tier=None,
):
    """Load the relation library and prune it.
    front_only=True keeps only the Pareto front in (k,n); per_point limits the number of representatives per (k,n) group
    (None keeps all, the default)."""
    lib = json.load(open(path, encoding="utf-8"))
    rels = [r for r in lib.get(family, []) if r["goal"] == goal]
    if layers is not None:
        rels = [r for r in rels if r["layers"] == layers]
    if max_n is not None:
        rels = [r for r in rels if r["n"] <= max_n]
    if min_n is not None:
        rels = [r for r in rels if r["n"] >= min_n]
    TIER_SIZE = {1: 3, 2: 5}  # tier 1 keeps 3 relations, tier 2 keeps 5, tier 3 (or None) keeps all
    if tier in TIER_SIZE:

        def _rank(r):
            zs = [b[1] for b in r["all_bits"]]
            return (r["n"], r["k"] + r["n"], max(zs) - min(zs), r["id"])

        rels = sorted(rels, key=_rank)[: TIER_SIZE[tier]]
    groups = {}
    for r in rels:
        groups.setdefault((r["k"], r["n"]), []).append(r)
    pts = sorted(groups)
    if front_only:
        pts = [p for p in pts if not any(q[0] <= p[0] and q[1] <= p[1] and q != p for q in pts)]
    out = []
    for p in pts:
        if max_k is not None and p[0] > max_k:
            continue
        rank = lambda r: (
            max(b[1] for b in r["all_bits"]) - min(b[1] for b in r["all_bits"]),
            sum(1 for b in r["all_bits"] if b[0] == "P_L"),
        )
        out += sorted(groups[p], key=rank)[:per_point]
    return out


def _layer_states(intermediate_states, final_state):
    last = intermediate_states[-1]
    prev = intermediate_states[-2]["pl_state"] if len(intermediate_states) >= 2 else None
    return {
        "A": prev,
        "T": last["temp_state_1"],
        "Y": last["temp_state_2"],
        "S": last["ps_state"],
        "P_L": last["pl_state"],
    }


def reset_unmix_counter():
    """Compatibility shim: legacy code depends on the global counter. The unmix variables now use stable keys,
    and the counter is no longer used on the normal path; it is used only when the caller passes no name (name=None).
    """
    _UNMIX_COUNTER[0] = 0


def _unmix(model, bit, cache, name=None):
    """unmix variable named by a stable key.

    The caller supplies a name of the form "A_z5_x0" (layer absolute-position column) and the variable becomes "unmix_<name>".
    The same bit therefore gets the same name in any process and any modelling order, without a module-level counter.
    When name=None the old counter is used for compatibility, which the normal path never needs.
    """
    key = id(bit)
    u = cache.get(key)
    if u is None:
        if name is None:
            _UNMIX_COUNTER[0] += 1
            vname = f"unmix_{_UNMIX_COUNTER[0]}"
        else:
            vname = f"unmix_{name}"
        u = model.addVar(vtype=GRB.BINARY, name=vname)
        model.addConstr(u <= 1 - bit.ul + bit.r + bit.b, name=f"{vname}_ub")
        cache[key] = u
    return u


def add_matching_relations(
    model,
    intermediate_states,
    final_state,
    goal="preimage",
    family="one_round",
    positions=range(64),
    lib_path=None,
    layers=None,
    max_k=None,
    max_n=None,
    front_only=False,
    per_point=None,
    per_position_max=1,
    accel_coef=None,
    cond_coef=None,
    verbose=True,
    tier=None,
    only_ids=None,
    only_lang=None,
):
    """Instantiate the relation library in the model. Returns (acceleration, condition_number, stats, per_pos)."""
    lib_path = Path(lib_path) if lib_path is not None else DEFAULT_LIBRARY_PATH
    if not lib_path.is_file():
        raise FileNotFoundError(f"relation library not found: {lib_path}")
    rels = load_library(
        str(lib_path), goal, family, layers, max_k, front_only, per_point, max_n, None, tier
    )
    if (
        only_ids is not None
    ):  # keep only the listed relations (single-relation activation experiments)
        rels = [
            r
            for r in rels
            if r["id"] in set(only_ids) and (only_lang is None or r.get("lang") == only_lang)
        ]
    states = _layer_states(intermediate_states, final_state)
    cache = {}
    acceleration, condition_number = [], []
    stats = dict(
        family=family,
        goal=goal,
        relations=len(rels),
        instances=0,
        unmix=0,
        activations=0,
        per_position_max=per_position_max,
    )
    stats["tier"] = tier
    stats["rel_ids"] = [r["id"] for r in rels]
    per_pos = {z0: [] for z0 in positions}
    for r in rels:
        if goal == "preimage":
            A = 1 if accel_coef is None else accel_coef
            C = r["n"] if cond_coef is None else cond_coef(r)
        else:
            A = 2 if accel_coef is None else accel_coef
            C = (4 + r["n"]) - 2 if cond_coef is None else cond_coef(r)
        for z0 in positions:
            a = model.addVar(vtype=GRB.BINARY, name=f"rel_{r['id']}_z{z0}")
            stats["activations"] += 1
            # Deduplicate after modulo mapping: different dz values can hit the same
            # state bit, producing identical activation rows.
            seen_bits = set()
            for L, dz, x in r["all_bits"]:
                _absz = (z0 + dz) % 64
                key = (L, _absz, x)
                if key in seen_bits:
                    continue
                seen_bits.add(key)
                bit = states[LAYER_KEY[L]][_absz][x]
                # stable key = layer absolute-position column, so the same bit keeps one name in any modelling order
                # [P1 UNMIX_ELIMINATED] 64-slice
                model.addConstr(a <= 1 - bit.ul + bit.r + bit.b)
            acceleration.append(a * A)
            condition_number.append(a * C)
            per_pos[z0].append(a)
            stats["instances"] += 1
    for z0, lst in per_pos.items():
        if per_position_max is not None and len(lst) > per_position_max:
            model.addConstr(gp.quicksum(lst) <= per_position_max, name=f"rel_per_pos_z{z0}")
    stats["unmix"] = len(cache)
    if verbose:
        print(
            f"[matching_relations] family={family} goal={goal} relations={stats['relations']} "
            f"positions={len(list(positions))} instances={stats['instances']} "
            f"unmix_vars={stats['unmix']} per_position_max={per_position_max}",
            flush=True,
        )
    return acceleration, condition_number, stats, per_pos
