"""MILP search for the 5-round Ascon-XOF preimage attack."""

import os

import gurobipy as gp
from gurobipy import GRB

from base_MILP.operation_MILP import Bit
from base_MILP.Ascon_MILP64 import (
    create_P_L_operation,
    create_first_P_L_operation,
    create_P_S_operation,
    create_second_P_S_operation,
    create_first_P_S_operation_first_one_padding2_projected,
)
from output.write_in_file_slice_64 import (
    write_Ascon_initial,
    write_Ascon_P,
    write_Ascon_temp_s1,
    write_Ascon_temp_s2,
)

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
NUM_ROUNDS = 3  # number of modelled rounds for the MitM part

model = gp.Model()
model.setParam("OutputFlag", 1)  # show the full Gurobi log
model.setParam("MIPFocus", 1)
model.setParam("TimeLimit", int(os.environ.get("TL", "180000")))
model.setParam("Threads", int(os.environ.get("THREADS", "6")))
model.setParam("Seed", int(os.environ.get("SEED", "1")))

# 1. Initial state of the attack. The last two rate slices are padding zeros,
# and every other rate bit is free with r + b <= 1.
initial_state = [[Bit(model, f"init_z{z}_x{x}", (0, 0, 0)) for x in range(5)] for z in range(64)]

for z in range(64):
    rate_bit = initial_state[z][0]
    if z < 64 - 2:
        rate_bit = Bit(model, f"init_z{z}_x0", (0, "*", "*"))
        model.addConstr(rate_bit.r + rate_bit.b <= 1, f"rate_r_b_exclusive_z{z}")
    initial_state[z][0] = rate_bit

red_vars_count = gp.quicksum(initial_state[z][0].r for z in range(64))
blue_vars_count = gp.quicksum(initial_state[z][0].b for z in range(64))
model.addConstr(blue_vars_count <= red_vars_count, name="blue_le_red")
model.addConstr(blue_vars_count <= 2, name="blue_upper_bound")

# 2. Apply the round functions.
intermediate_states = []
current_state = initial_state

for round_num in range(NUM_ROUNDS):
    if round_num == 0:
        ps_state, ps_vars = create_first_P_S_operation_first_one_padding2_projected(
            model, current_state, f"round{round_num}_PS"
        )
        temp_state_1 = None
        temp_state_2 = None
    elif round_num == 1:
        temp_state_1, temp_state_2, ps_state, ps_vars = create_second_P_S_operation(
            model, current_state, f"round{round_num}_PS"
        )
    else:
        temp_state_1, temp_state_2, ps_state, ps_vars = create_P_S_operation(
            model, current_state, f"round{round_num}_PS"
        )

    if round_num == 0:
        pl_state, pl_vars = create_first_P_L_operation(model, ps_state, f"round{round_num}_PL")
    else:
        pl_state, pl_vars = create_P_L_operation(model, ps_state, f"round{round_num}_PL")

    intermediate_states.append(
        {
            "temp_state_1": temp_state_1,
            "temp_state_2": temp_state_2,
            "ps_state": ps_state,
            "ps_vars": ps_vars,
            "pl_state": pl_state,
            "pl_vars": pl_vars,
            "round_num": round_num,
        }
    )
    current_state = pl_state

final_state = current_state

# 3. Accounting of the bit cancellations.
delta_total_r = 0
delta_total_b = 0

for round_state in intermediate_states:
    ps_vars = round_state["ps_vars"]
    if round_state["round_num"] > 0:
        for z in range(64):
            for x in range(5):
                for key in ["temp1", "temp2", "new"]:
                    k = f"{key}_z{z}_x{x}"
                    if k in ps_vars:
                        delta_total_r += ps_vars[k]["delta_r"]
                        delta_total_b += ps_vars[k]["delta_b"]
    pl_vars = round_state["pl_vars"]
    for z in range(64):
        for x in range(5):
            k = f"new_z{z}_x{x}"
            if k in pl_vars:
                delta_total_r += pl_vars[k]["delta_r"]
                delta_total_b += pl_vars[k]["delta_b"]

# 4. Matching relations from the relation library.
REL_TIER = int(os.environ.get("TIER", "1"))

from base_MILP.matching_relations import add_matching_relations

acceleration, condition_number, _rel_stats, _rel_per_pos = add_matching_relations(
    model,
    intermediate_states,
    final_state,
    goal="preimage",
    family="two_round",
    positions=range(64),
    tier=REL_TIER,
    lib_path=os.path.join(BASE_DIR, "lib", "relations_library_dedup.json"),
    per_position_max=None,
    verbose=True,
)

for z in range(64):
    model.addConstr(gp.quicksum(_rel_per_pos[z]) <= 1, name=f"slice_excl_z{z}")

# 5. Objective.
temp_degree = model.addVar(vtype=GRB.INTEGER, name="complexity")
model.addConstr(temp_degree <= red_vars_count - delta_total_r - gp.quicksum(condition_number))
model.addConstr(temp_degree <= blue_vars_count - delta_total_b - gp.quicksum(condition_number))
model.addConstr(temp_degree <= gp.quicksum(acceleration))
model.setObjective(temp_degree, GRB.MAXIMIZE)
model.optimize()

# 6. Write the characteristic.
output_name = os.environ.get("OUT", "F2_xof5")
output_file = open(f"{output_name}_new.py", "w")
output_file.write(f"Red_variables={red_vars_count.getValue() - delta_total_r.getValue()}\n")
output_file.write(f"temp_degree={temp_degree.x}\n")
row_num = 0
initial_state_latex = write_Ascon_initial(initial_state, 64, row_num, dict(), "$A$")
output_file.write(f"initial_state_output = {initial_state_latex}\n")

intermediate_states_output = []
state_index = 1

for round_state in intermediate_states:
    round_state_output = dict()
    round_state_output["round_num"] = round_state["round_num"]
    ps_vars = round_state["ps_vars"]
    pl_vars = round_state["pl_vars"]

    if round_state["round_num"] > 0:
        row_num += 0.4
        temp1_latex = write_Ascon_temp_s1(
            round_state["temp_state_1"], 64, row_num, ps_vars, f"$t_1{state_index}$"
        )
        round_state_output["temp_state_1"] = temp1_latex
        row_num += 0.4
        temp2_latex = write_Ascon_temp_s2(
            round_state["temp_state_2"], 64, row_num, ps_vars, f"$t_2{state_index}$"
        )
        round_state_output["temp_state_2"] = temp2_latex
        row_num += 0.4
        ps_latex = write_Ascon_P(
            round_state["ps_state"], 64, row_num, ps_vars, f"$P_S{state_index}$"
        )
        round_state_output["ps_state"] = ps_latex
    else:
        row_num += 0.4
        ps_latex = write_Ascon_initial(
            round_state["ps_state"], 64, row_num, ps_vars, f"$P_S{state_index}$"
        )
        round_state_output["ps_state"] = ps_latex

    row_num += 0.4
    pl_latex = write_Ascon_P(round_state["pl_state"], 64, row_num, pl_vars, f"$P_L{state_index}$")
    round_state_output["pl_state"] = pl_latex
    intermediate_states_output.append(round_state_output)
    state_index += 1

output_file.write(f"intermediate_states_output={intermediate_states_output}")
output_file.close()

print("=" * 60)
print("objective =", temp_degree.x)
print("characteristic written to", output_name + "_new.py")
model.dispose()
