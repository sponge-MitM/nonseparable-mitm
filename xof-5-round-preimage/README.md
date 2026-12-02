# 5-round Ascon-XOF preimage: MILP search

This folder holds the MILP program that searches for the matching relations and the characteristic of the 5-round Ascon-XOF preimage attack reported in the paper.

## Contents

| Path | Role |
|---|---|
| m2_xof5.py | the search program: builds the model, plugs in the two-round relations of the library and optimises the characteristic |
| base_MILP/Ascon_MILP64.py | the 64-slice MILP model of the state, the round functions and the bit-cancellation accounting |
| base_MILP/operation_MILP.py | the MILP encodings of the XOR, chi and linear-layer constraints |
| base_MILP/matching_relations.py | loads the relation library and instantiates the relations in the model |
| output/write_in_file_slice_64.py | writes the resulting characteristic |
| lib/relations_library_dedup.json | the relation library used by this attack |
| run.bat | sets PYTHONPATH and the environment variables, then starts the search |

## Requirements

Python 3.10 or newer with gurobipy and a Gurobi licence.

## Run

    run.bat

or, equivalently,

    set PYTHONPATH=%cd%
    set THREADS=10 & set TIER=1 & set TL=60000 & set OUT=F2_xof5
    python -u m2_xof5.py

## Environment variables

| Variable | Meaning | Default |
|---|---|---|
| THREADS | number of Gurobi threads | 6 |
| TIER | relations taken from the library: 1 takes the best 3, 2 the best 5, 3 all | 1 |
| TL | time limit of the solve in seconds | 180000 |
| SEED | Gurobi random seed | 1 |
| OUT | prefix of the written characteristic file | F2_xof5 |

## Output

The program prints the MILP objective, that is the number of bit cancellations of the characteristic, and writes the colouring to OUT_new.py. The colouring is the input of the characteristic figure of this attack, and it gives the initial red and blue bits, the cancellations and the matching columns listed in the result table.

All files are UTF-8 plain text and every identifier, comment and message is in English.
