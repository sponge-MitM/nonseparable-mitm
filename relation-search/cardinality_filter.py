"""Exact full-target-input support helpers for CURRENT condition-first model.
This file no longer enumerates arbitraryB or runs a cardinality-only filter.
Use condition_first_catalog and condition_first_table for candidate generation.
"""

from pathlib import Path
import argparse, collections, json, re

OFFSETS = ((19, 28), (61, 39), (1, 6), (10, 17), (7, 41))
POSITIONS = sorted({0} | {x for pair in OFFSETS for x in pair})
ALL = (1 << 32) - 1
TOKEN = re.compile(r"([ATVSU]+)\[(\d+)\]\[(\d+)\]")


def state(a):
    A = tuple((a >> i) & 1 for i in range(5))
    T = (A[0] ^ A[4], A[1], A[1] ^ A[2], A[3], A[3] ^ A[4])
    V = tuple(T[i] ^ ((1 ^ T[(i + 1) % 5]) & T[(i + 2) % 5]) for i in range(5))
    S = (V[0] ^ V[4], V[1] ^ V[0], 1 ^ V[2], V[2] ^ V[3], V[4])
    return {"A": A, "T": T, "V": V, "S": S, "U": A}


STATES = tuple(state(a) for a in range(32))
PS = tuple(sum(b << i for i, b in enumerate(s["S"])) for s in STATES)
assert sorted(PS) == list(range(32))


def mask(values):
    return sum(1 << v for v in set(values))


def values(bitmap, n=32):
    return [i for i in range(n) if bitmap >> i & 1]


def parse_conditions(strings):
    result = []
    for eq in strings:
        lhs, sep, rhs = eq.partition("=")
        assert sep and rhs.strip() in ("0", "1"), eq
        refs = [(L, int(z), int(i)) for L, z, i in TOKEN.findall(lhs)]
        refs += [("U", 0, int(i)) for i in re.findall(r"\bu([0-4])\b", lhs)]
        assert refs, eq
        result.append((refs, int(rhs.strip())))
    return result


def guard_ok(u, guards):
    return all((sum((u >> i) & 1 for L, z, i in refs) & 1) == rhs for refs, rhs in guards)


def local_image(z, domain):
    return {
        sum(((PS[a] >> lane) & 1) << lane for lane, (r, s) in enumerate(OFFSETS) if z in (0, r, s))
        for a in domain
    }


def xor_product(images):
    out = {0}
    for image in images:
        out = {a ^ b for a in out for b in image}
    return out


def from_witness(r):
    domains = {p["z"]: values(p["domain32"]) for p in r["locals"]}
    reachable = xor_product(local_image(z, domains.get(z, range(32))) for z in POSITIONS)
    guards = []
    for g in r.get("terminal_guards", []):
        lanes = g.get("lanes")
        if lanes is None:
            lanes = [i for L, i in g["bits"]]
        guards.append(([("U", 0, i) for i in lanes], g["rhs"]))
    return {u for u in reachable if guard_ok(u, guards)}


def one_round(row):
    local = []
    guards = []
    for refs, rhs in parse_conditions(row["conditions"]):
        if all(L == "U" and z == 0 for L, z, i in refs):
            guards.append((refs, rhs))
        else:
            assert len({z for L, z, i in refs}) == 1 and all(
                L in ("A", "T", "V", "S") for L, z, i in refs
            )
            local.append((refs, rhs))
    images = []
    for z in POSITIONS:
        equations = [(refs, rhs) for refs, rhs in local if refs[0][1] == z]
        domain = [
            a
            for a in range(32)
            if all(
                (sum(STATES[a][L][i] for L, zz, i in refs) & 1) == rhs for refs, rhs in equations
            )
        ]
        images.append(local_image(z, domain))
    return {u for u in xor_product(images) if guard_ok(u, guards)}


def diffusion_invertibility():
    # Linear-map rank is used ONLY to prove the physical P_L bijective; it is
    # never a matching-equation rank or replacement for actual auxiliary count.
    ranks = []
    for r, s in OFFSETS:
        basis = {}
        for j in range(64):
            column = (1 << j) ^ (1 << ((j - r) % 64)) ^ (1 << ((j - s) % 64))
            while column:
                pivot = column.bit_length() - 1
                if pivot in basis:
                    column ^= basis[pivot]
                else:
                    basis[pivot] = column
                    break
        ranks.append(len(basis))
    assert ranks == [64] * 5
    return ranks


RANKS = diffusion_invertibility()


def two_round(row):
    # The historical E for these three type2 rows reads only intermediate U.
    # P_L is a bijection of the full free S state: every U state is realizable.
    # Therefore independent U[z] domains give the EXACT target 5-bit image,
    # even when selected K additionally mixes S and U (K has no fixed values).
    conditions = parse_conditions(row["conditions"])
    assert all(
        all(L == "U" for L, z, i in refs) and len({z for L, z, i in refs}) == 1
        for refs, rhs in conditions
    )
    assert all(refs[0][1] in POSITIONS for refs, rhs in conditions)
    images = []
    for z in POSITIONS:
        equations = [(refs, rhs) for refs, rhs in conditions if refs[0][1] == z]
        domain = [
            u
            for u in range(32)
            if all((sum((u >> i) & 1 for L, zz, i in refs) & 1) == rhs for refs, rhs in equations)
        ]
        images.append(local_image(z, domain))
    return xor_product(images)
