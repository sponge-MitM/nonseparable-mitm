# Relation search

This folder holds the search that constructs the matching relations used by the attack program in `../xof-5-round-preimage/`.

## Pipeline

| Step | Program | Output |
|---|---|---|
| 1 | `local_catalog.py` | local P_S relation profiles, type 1 and type 2 |
| 2 | `lift_profiles.py` | lift of the profiles to the target budget table |
| 3 | `condition_first_catalog.py` | conditional input bank with halving certificates, 333 accepted domains |
| 4 | `balanced_forward_expansion.py` | balanced expansion of each target through the preceding P_S layers, 377 witnesses |
| 5 | `direct_input_relations.py` | direct-input relations with zero auxiliary equations |
| 6 | `compose_relations.py` | composed one-round and two-round output relations, including the over-cap candidates |

`cardinality_filter.py` and `seed_expansion.py` are support modules used by the steps above.

## Requirements

Python 3.11 or newer, standard library only.

## Run

```
python -B run.py            # whole chain
python -B run.py --steps 3  # a single step
```

Every program takes a few seconds to a few minutes and writes its JSON result into this folder.

## Data

`data/` holds the two input inventories: `legacy_relations.json` and `valid_relations.json`. The over-cap candidates are not stored, step 6 regenerates them as `overcap_relations.json`.

## Record format

A relation record carries its identifier, the goal (`preimage` or `collision`), the language, the layer set, the number `k` of selected state bits, the number `n` of auxiliary equations, the bit references, the conditions, and the equation it realises. The attack program reads `id`, `goal`, `lang`, `layers`, `k`, `n`, `bits`, `conds`, `cond_bits`, `all_bits` and `eq`.

All files are UTF-8 plain text, formatted with black at line length 100, and every identifier, comment and message is in English.
