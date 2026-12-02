from base_MILP.operation_MILP import *

slice_number = 64  # Number of slices


def _zero_delta():
    return {"delta_r": 0, "delta_b": 0, "linear_delta_r": 0}


def _xor_output_bit(model, inputs, name, xor_fn, bit_type=("*", "*", "*"), track_linear=False):
    """Lazy materialisation of an XOR output bit.

    * all inputs constant zero -> constant Bit (0,0,0); no variables/rows;
    * exactly one non-constant input -> XOR with constants is the identity, so
      the input Bit itself is reused; no variables/rows;
    * otherwise -> create the output Bit and call the usual XOR encoding.
    Integer feasible region is unchanged; this only avoids orphan variables.
    """
    nonconstant = [b for b in inputs if not is_const_zero_bit(b)]
    if not nonconstant:
        return Bit(model, name, (0, 0, 0)), _zero_delta()
    if len(nonconstant) == 1:
        return nonconstant[0], _zero_delta()
    output = Bit(model, name, bit_type)
    return output, xor_fn(model, inputs, output, name, track_linear=track_linear)


def create_P_L_operation(model, old_state, operation_name="P_L", track_linear=False):
    """
    MILP modeling for P_L function

    Parameters:
        pass
    - model: Gurobi model object
    - old_state: 64x5 2D state array [z][x]
    - operation_name: Operation name for variable naming

    Returns:
        pass
    - new_state: New state after P_L operation
    - P_L_vars: Variables related to P_L operation
    """

    # Initialize new state
    new_state = [[None for _ in range(5)] for _ in range(slice_number)]
    P_L_vars = {}

    # Define index offsets for each column
    offsets = [[19, 28], [61, 39], [1, 6], [10, 17], [7, 41]]  # x=0  # x=1  # x=2  # x=3  # x=4

    # Calculate new state
    for z in range(slice_number):
        for x in range(5):
            # Get input bits
            input_bits = [
                old_state[z][x],  # old_state[z][x]
                old_state[(z + offsets[x][0]) % slice_number][x],  # first offset
                old_state[(z + offsets[x][1]) % slice_number][x],  # second offset
            ]

            # Lazy output: constant/identity XORs allocate no variables
            _name = f"{operation_name}_new_z{z}_x{x}"
            new_bit, xor_vars = _xor_output_bit(
                model, input_bits, _name, xor_with_ul_input_no_delta_b, track_linear=track_linear
            )

            # Store new state and variables
            new_state[z][x] = new_bit
            P_L_vars[f"new_z{z}_x{x}"] = xor_vars

    return new_state, P_L_vars


def create_first_P_L_operation(model, old_state, operation_name="P_L", track_linear=False):
    """
    MILP modeling for first round P_L function (special handling)

    Parameters:
        pass
    - model: Gurobi model object
    - old_state: 64x5 2D state array [z][x]
    - operation_name: Operation name for variable naming

    Returns:
        pass
    - new_state: New state after P_L operation
    - P_L_vars: Variables related to P_L operation
    """

    # Initialize new state
    new_state = [[None for _ in range(5)] for _ in range(slice_number)]
    P_L_vars = {}

    # Define index offsets for each column
    offsets = [[19, 28], [61, 39], [1, 6], [10, 17], [7, 41]]  # x=0  # x=1  # x=2  # x=3  # x=4

    # Calculate new state
    for z in range(slice_number):
        for x in range(5):
            # Get input bits
            input_bits = [
                old_state[z][x],  # old_state[z][x]
                old_state[(z + offsets[x][0]) % slice_number][x],  # first offset
                old_state[(z + offsets[x][1]) % slice_number][x],  # second offset
            ]

            # Lazy output: constant/identity XORs allocate no variables
            _name = f"{operation_name}_new_z{z}_x{x}"
            new_bit, xor_vars = _xor_output_bit(
                model,
                input_bits,
                _name,
                xor_with_ul0_input_allow_delta_b,
                bit_type=(0, "*", "*"),
                track_linear=track_linear,
            )

            # Store new state and variables
            new_state[z][x] = new_bit
            P_L_vars[f"new_z{z}_x{x}"] = xor_vars

    return new_state, P_L_vars


def create_P_S_operation(model, old_state, operation_name="P_S", track_linear=False):
    """
    MILP modeling for P_S function

    Parameters:
        pass
    - model: Gurobi model object
    - old_state: 64x5 2D state array [z][x]
    - operation_name: Operation name for variable naming

    Returns:
        pass
    - temp_state_1: Intermediate state after XOR operation in P_S
    - temp_state_2: Intermediate state after chi operation in P_S
    - new_state: New state output by P_S
    - P_S_vars: Variables related to P_S operation
    """

    # Initialize intermediate states and new state
    temp_state_1 = [[None for _ in range(5)] for _ in range(slice_number)]
    temp_state_2 = [[None for _ in range(5)] for _ in range(slice_number)]
    new_state = [[None for _ in range(5)] for _ in range(slice_number)]
    P_S_vars = {}

    # Step 1: Calculate temp_state_1
    for z in range(slice_number):
        # x=0: temp_state_1[z][0] = old_state[z][0] + old_state[z][4]
        _name = f"{operation_name}_temp1_z{z}_x0"
        bit0, xor_vars0 = _xor_output_bit(
            model,
            [old_state[z][0], old_state[z][4]],
            _name,
            xor_with_ul_input_no_delta_b,
            track_linear=track_linear,
        )
        temp_state_1[z][0] = bit0
        P_S_vars[f"temp1_z{z}_x0"] = xor_vars0

        # x=1: temp_state_1[z][1] = old_state[z][1] (direct copy)
        temp_state_1[z][1] = old_state[z][1]
        P_S_vars[f"temp1_z{z}_x1"] = {"delta_r": 0, "delta_b": 0}

        # x=2: temp_state_1[z][2] = old_state[z][1] + old_state[z][2]
        _name = f"{operation_name}_temp1_z{z}_x2"
        bit2, xor_vars2 = _xor_output_bit(
            model,
            [old_state[z][1], old_state[z][2]],
            _name,
            xor_with_ul_input_no_delta_b,
            track_linear=track_linear,
        )
        temp_state_1[z][2] = bit2
        P_S_vars[f"temp1_z{z}_x2"] = xor_vars2

        # x=3: temp_state_1[z][3] = old_state[z][3] (direct copy)
        temp_state_1[z][3] = old_state[z][3]
        P_S_vars[f"temp1_z{z}_x3"] = {"delta_r": 0, "delta_b": 0}

        # x=4: temp_state_1[z][4] = old_state[z][3] + old_state[z][4]
        _name = f"{operation_name}_temp1_z{z}_x4"
        bit4, xor_vars4 = _xor_output_bit(
            model,
            [old_state[z][3], old_state[z][4]],
            _name,
            xor_with_ul_input_no_delta_b,
            track_linear=track_linear,
        )
        temp_state_1[z][4] = bit4
        P_S_vars[f"temp1_z{z}_x4"] = xor_vars4

    # Step 2: Calculate temp_state_2 (XAND unified encoding: temp2[x] = temp1[x] ⊕ (temp1[x+1]∧temp1[x+2]))
    for z in range(slice_number):
        for x in range(5):
            # Create XOR (XAND) operation bit
            xor_bit_name = f"{operation_name}_xor_z{z}_x{x}"
            _x0, _x1, _x2 = (
                temp_state_1[z][x],
                temp_state_1[z][(x + 1) % 5],
                temp_state_1[z][(x + 2) % 5],
            )
            if all(is_const_zero_bit(b) for b in (_x0, _x1, _x2)):
                # All inputs constant: XAND output is constant; no vars/rows.
                xor_bit = Bit(model, xor_bit_name, (0, 0, 0))
                xand_vars = _zero_delta()
            else:
                xor_bit = Bit(model, xor_bit_name, ("*", "*", "*"))
                if track_linear:
                    # Linear accounting needs the AND output's ul, which the
                    # compact XAND projects away.  Use the explicit old AND+XOR
                    # composition in the _space model only.
                    and_bit = Bit(model, xor_bit_name + "_and", ("*", "*", "*"))
                    and_operation(model, _x1, _x2, and_bit, f"{operation_name}_and_z{z}_x{x}")
                    xand_vars = xor_with_ul_input_no_delta_b(
                        model, [_x0, and_bit], xor_bit, xor_bit_name, track_linear=True
                    )
                else:
                    # XAND: y = x0 ⊕ (x1∧x2), eliminating the intermediate and_bit
                    xand_vars = xand_operation(
                        model, _x0, _x1, _x2, xor_bit, operation_name=xor_bit_name
                    )
            temp_state_2[z][x] = xor_bit
            P_S_vars[f"temp2_z{z}_x{x}"] = xand_vars
            # Backward-compatible interface: keep the and_ entry (attack scripts only perform an in check)
            P_S_vars[f"and_z{z}_x{x}"] = {"quad": 0}

    # Step 3: Calculate new_state
    for z in range(slice_number):
        # x=0: new_state[z][0] = temp_state_2[z][0] + temp_state_2[z][4]
        _name = f"{operation_name}_new_z{z}_x0"
        new_bit0, xor_vars_new0 = _xor_output_bit(
            model,
            [temp_state_2[z][0], temp_state_2[z][4]],
            _name,
            xor_with_ul_input_no_delta_b,
            track_linear=track_linear,
        )
        new_state[z][0] = new_bit0
        P_S_vars[f"new_z{z}_x0"] = xor_vars_new0

        # x=1: new_state[z][1] = temp_state_2[z][1] + temp_state_2[z][0]
        _name = f"{operation_name}_new_z{z}_x1"
        new_bit1, xor_vars_new1 = _xor_output_bit(
            model,
            [temp_state_2[z][1], temp_state_2[z][0]],
            _name,
            xor_with_ul_input_no_delta_b,
            track_linear=track_linear,
        )
        new_state[z][1] = new_bit1
        P_S_vars[f"new_z{z}_x1"] = xor_vars_new1

        # x=2: new_state[z][2] = temp_state_2[z][2] + 1 (direct copy)
        new_state[z][2] = temp_state_2[z][2]
        P_S_vars[f"new_z{z}_x2"] = {"delta_r": 0, "delta_b": 0}

        # x=3: new_state[z][3] = temp_state_2[z][2] + temp_state_2[z][3]
        _name = f"{operation_name}_new_z{z}_x3"
        new_bit3, xor_vars_new3 = _xor_output_bit(
            model,
            [temp_state_2[z][2], temp_state_2[z][3]],
            _name,
            xor_with_ul_input_no_delta_b,
            track_linear=track_linear,
        )
        new_state[z][3] = new_bit3
        P_S_vars[f"new_z{z}_x3"] = xor_vars_new3

        # x=4: new_state[z][4] = temp_state_2[z][4] (direct copy)
        new_state[z][4] = temp_state_2[z][4]
        P_S_vars[f"new_z{z}_x4"] = {"delta_r": 0, "delta_b": 0}

    return temp_state_1, temp_state_2, new_state, P_S_vars


def create_second_P_S_operation(model, old_state, operation_name="P_S", track_linear=False):
    """
    MILP modeling for P_S function

    Parameters:
        pass
    - model: Gurobi model object
    - old_state: 64x5 2D state array [z][x]
    - operation_name: Operation name for variable naming

    Returns:
        pass
    - temp_state_1: Intermediate state after XOR operation in P_S
    - temp_state_2: Intermediate state after chi operation in P_S
    - new_state: New state output by P_S
    - P_S_vars: Variables related to P_S operation
    """

    # Initialize intermediate states and new state
    temp_state_1 = [[None for _ in range(5)] for _ in range(slice_number)]
    temp_state_2 = [[None for _ in range(5)] for _ in range(slice_number)]
    new_state = [[None for _ in range(5)] for _ in range(slice_number)]
    P_S_vars = {}

    # Step 1: Calculate temp_state_1
    # Note: old_state is the output of the first P_L, so every bit has ul constant
    # 0; therefore temp1's XOR uses the ul0 special version and the output bit is
    # also declared as (0,*,*) (ul constant 0 folds all downstream pure-u / ul∧b
    # indicators to 0).
    for z in range(slice_number):
        # x=0: temp_state_1[z][0] = old_state[z][0] + old_state[z][4]
        _name = f"{operation_name}_temp1_z{z}_x0"
        bit0, xor_vars0 = _xor_output_bit(
            model,
            [old_state[z][0], old_state[z][4]],
            _name,
            xor_with_ul0_input_no_delta_b,
            bit_type=(0, "*", "*"),
            track_linear=track_linear,
        )
        temp_state_1[z][0] = bit0
        P_S_vars[f"temp1_z{z}_x0"] = xor_vars0

        # x=1: temp_state_1[z][1] = old_state[z][1] (direct copy)
        temp_state_1[z][1] = old_state[z][1]
        P_S_vars[f"temp1_z{z}_x1"] = {"delta_r": 0, "delta_b": 0}

        # x=2: temp_state_1[z][2] = old_state[z][1] + old_state[z][2]
        _name = f"{operation_name}_temp1_z{z}_x2"
        bit2, xor_vars2 = _xor_output_bit(
            model,
            [old_state[z][1], old_state[z][2]],
            _name,
            xor_with_ul0_input_no_delta_b,
            bit_type=(0, "*", "*"),
            track_linear=track_linear,
        )
        temp_state_1[z][2] = bit2
        P_S_vars[f"temp1_z{z}_x2"] = xor_vars2

        # x=3: temp_state_1[z][3] = old_state[z][3] (direct copy)
        temp_state_1[z][3] = old_state[z][3]
        P_S_vars[f"temp1_z{z}_x3"] = {"delta_r": 0, "delta_b": 0}

        # x=4: temp_state_1[z][4] = old_state[z][3] + old_state[z][4]
        _name = f"{operation_name}_temp1_z{z}_x4"
        bit4, xor_vars4 = _xor_output_bit(
            model,
            [old_state[z][3], old_state[z][4]],
            _name,
            xor_with_ul0_input_no_delta_b,
            bit_type=(0, "*", "*"),
            track_linear=track_linear,
        )
        temp_state_1[z][4] = bit4
        P_S_vars[f"temp1_z{z}_x4"] = xor_vars4

    # Step 2: Calculate temp_state_2 (XAND ul0 unified encoding; input temp1 bits are of type (0,*,*))
    for z in range(slice_number):
        for x in range(5):
            # Create XOR (XAND) operation bit
            xor_bit_name = f"{operation_name}_xor_z{z}_x{x}"
            _x0, _x1, _x2 = (
                temp_state_1[z][x],
                temp_state_1[z][(x + 1) % 5],
                temp_state_1[z][(x + 2) % 5],
            )
            if all(is_const_zero_bit(b) for b in (_x0, _x1, _x2)):
                # All inputs constant: XAND output is constant; no vars/rows.
                xor_bit = Bit(model, xor_bit_name, (0, 0, 0))
                xand_vars = _zero_delta()
            else:
                xor_bit = Bit(model, xor_bit_name, ("*", "*", "*"))
                if track_linear:
                    # Same reason as the general P_S: the AND output's ul is
                    # needed for linear accounting, so use explicit AND+XOR.
                    and_bit = Bit(model, xor_bit_name + "_and", ("*", "*", "*"))
                    and_operation_ul0(model, _x1, _x2, and_bit, f"{operation_name}_and_z{z}_x{x}")
                    xand_vars = xor_with_ul_input_no_delta_b(
                        model, [_x0, and_bit], xor_bit, xor_bit_name, track_linear=True
                    )
                elif x == 0 and is_const_zero_bit(old_state[z][2]):
                    # x=0 cross-operation special case: temp1[z][2] is produced by a
                    # single-input XOR (old[z][2] is a filtered constant zero), guaranteeing
                    # b2==b1 and r2<=r1, so use the compressed encoding (12 constraints,
                    # see xand_operation_ul0_x0).
                    xand_vars = xand_operation_ul0_x0(
                        model, _x0, _x1, _x2, xor_bit, operation_name=xor_bit_name
                    )
                else:
                    xand_vars = xand_operation_ul0(
                        model, _x0, _x1, _x2, xor_bit, operation_name=xor_bit_name
                    )
            temp_state_2[z][x] = xor_bit
            P_S_vars[f"temp2_z{z}_x{x}"] = xand_vars
            # Backward-compatible interface: keep the and_ entry (attack scripts only perform an in check)
            P_S_vars[f"and_z{z}_x{x}"] = {"quad": 0}

    # Step 3: Calculate new_state
    for z in range(slice_number):
        # x=0: new_state[z][0] = temp_state_2[z][0] + temp_state_2[z][4]
        _name = f"{operation_name}_new_z{z}_x0"
        new_bit0, xor_vars_new0 = _xor_output_bit(
            model,
            [temp_state_2[z][0], temp_state_2[z][4]],
            _name,
            xor_with_ul_input_no_delta_b,
            track_linear=track_linear,
        )
        new_state[z][0] = new_bit0
        P_S_vars[f"new_z{z}_x0"] = xor_vars_new0

        # x=1: new_state[z][1] = temp_state_2[z][1] + temp_state_2[z][0]
        _name = f"{operation_name}_new_z{z}_x1"
        new_bit1, xor_vars_new1 = _xor_output_bit(
            model,
            [temp_state_2[z][1], temp_state_2[z][0]],
            _name,
            xor_with_ul_input_no_delta_b,
            track_linear=track_linear,
        )
        new_state[z][1] = new_bit1
        P_S_vars[f"new_z{z}_x1"] = xor_vars_new1

        # x=2: new_state[z][2] = temp_state_2[z][2] + 1 (direct copy)
        new_state[z][2] = temp_state_2[z][2]
        P_S_vars[f"new_z{z}_x2"] = {"delta_r": 0, "delta_b": 0}

        # x=3: new_state[z][3] = temp_state_2[z][2] + temp_state_2[z][3]
        _name = f"{operation_name}_new_z{z}_x3"
        new_bit3, xor_vars_new3 = _xor_output_bit(
            model,
            [temp_state_2[z][2], temp_state_2[z][3]],
            _name,
            xor_with_ul_input_no_delta_b,
            track_linear=track_linear,
        )
        new_state[z][3] = new_bit3
        P_S_vars[f"new_z{z}_x3"] = xor_vars_new3

        # x=4: new_state[z][4] = temp_state_2[z][4] (direct copy)
        new_state[z][4] = temp_state_2[z][4]
        P_S_vars[f"new_z{z}_x4"] = {"delta_r": 0, "delta_b": 0}

    return temp_state_1, temp_state_2, new_state, P_S_vars


def create_first_P_S_operation_first_one_padding2_projected(model, old_state, operation_name="P_S"):
    new_state = [
        [Bit(model, bit_type=(0, "*", "*"))]
        + [Bit(model, bit_type=(0, 0, 0)) for _ in range(2)]
        + [Bit(model, bit_type=(0, "*", "*")), Bit(model, bit_type=(0, "*", "*"))]
        for _ in range(slice_number - 2)
    ] + [[Bit(model, bit_type=(0, 0, 0)) for _ in range(5)] for _ in range(2)]
    P_S_vars = dict()
    for z in range(slice_number - 2):
        R, Bv = old_state[z][0].r, old_state[z][0].b
        r0, b0 = new_state[z][0].r, new_state[z][0].b
        r3, b3 = new_state[z][3].r, new_state[z][3].b
        r4, b4 = new_state[z][4].r, new_state[z][4].b
        model.addConstr(r0 <= R)
        model.addConstr(r3 <= R)
        model.addConstr(r4 <= R)
        model.addConstr(b0 <= Bv)
        model.addConstr(b3 <= Bv)
        model.addConstr(b4 <= Bv)
        model.addConstr(r0 + r4 >= R)
        model.addConstr(b0 + b4 >= Bv)
        new_state[z][1].r = old_state[z][0].r
        new_state[z][1].b = old_state[z][0].b
        P_S_vars[f"{z}_vars"] = (0, 0, 0)
    for z in (slice_number - 2, slice_number - 1):
        P_S_vars[f"{z}_vars"] = (0, 0, 0)
    return new_state, P_S_vars
