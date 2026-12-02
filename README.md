# nonseparable-mitm

Code for the conditional non-separable meet-in-the-middle framework on Ascon, accompanying the paper.

## Contents

| Path | What it is |
|---|---|
| `relation-search/` | the search that constructs the matching relations: it enumerates the local relations of the substitution layer, composes the one-round and two-round output relations and records the physical implementations |
| `xof-5-round-preimage/` | the MILP program that uses the relation library to search for the characteristic of the 5-round Ascon-XOF preimage attack |
| `experiments/ascon32/` | the verification experiment on the 32-bit-word variant of Ascon, comparing exhaustive search, MitM with separable matching and MitM with separable and non-separable matching |

## Requirements

- Python 3.11 or newer, standard library only, for the relation search.
- Python 3.10 or newer with `gurobipy` and a Gurobi licence, for the MILP search.
- Node.js v24.19.0, for the experiment.

## Run the relation search

```
cd relation-search
python -B run.py
```

Step 2 of the chain prints the number of accepted input domains, 333 for the current input bank. See `relation-search/README.md` for the individual steps and the data format.

## Run the MILP search

```
cd xof-5-round-preimage
run.bat
```

The program prints the MILP objective and writes the characteristic colouring into the same folder. See `xof-5-round-preimage/README.md` for the environment variables and the output format.

## Run the experiment

```
cd experiments/ascon32
node ascon32_node_mask_benchmark.cjs
```

## Layout

```
.
├── README.md
├── relation-search/
│   ├── run.py                    driver
│   ├── local_catalog.py          local P_S profiles
│   ├── condition_first_catalog.py  conditional input bank
│   ├── balanced_forward_expansion.py  expansion through the preceding P_S layers
│   ├── direct_input_relations.py  direct-input relations
│   ├── build_tables.py           merge the inventories
│   ├── compose_relations.py      compose and classify output relations
│   ├── search_output_relations.py  search output relations
│   ├── ascon_circuit.py, lift_profiles.py, cardinality_filter.py, condition_first_table.py  support modules
│   └── data/                     input inventories
├── xof-5-round-preimage/
│   ├── README.md
│   ├── m2_xof5.py
│   ├── run.bat
│   ├── base_MILP/
│   ├── output/
│   └── lib/                      relation library consumed by the search
└── experiments/
    └── ascon32/
```

All files are UTF-8 plain text and every identifier, comment and message is in English.
