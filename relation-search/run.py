"""Run the relation search.

1. local_catalog.py            enumerate the local P_S relation profiles (type 1 and type 2)
2. lift_profiles.py            lift the profiles to the target budget table
3. condition_first_catalog.py  build the conditional input bank with its halving certificates
4. balanced_forward_expansion.py  expand each target through the preceding P_S layers
5. direct_input_relations.py   enumerate the direct-input relations with zero auxiliary equations
6. compose_relations.py        compose and classify the output relations

Usage:  python -B run.py [--steps 1,2,3,4,5,6]
"""

import argparse
import subprocess
from pathlib import Path

HERE = Path(__file__).resolve().parent

STEPS = {
    1: ["python", "-B", "local_catalog.py"],
    2: ["python", "-B", "lift_profiles.py"],
    3: ["python", "-B", "condition_first_catalog.py", "--data", str(HERE)],
    4: ["python", "-B", "balanced_forward_expansion.py", "--data", str(HERE)],
    5: ["python", "-B", "direct_input_relations.py", "--out-dir", str(HERE)],
    6: ["python", "-B", "compose_relations.py"],
}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--steps", default="1,2,3,4,5,6", help="comma separated step numbers, default: all"
    )
    args = parser.parse_args()
    for step in [int(x) for x in args.steps.split(",") if x.strip()]:
        if step not in STEPS:
            raise SystemExit(f"unknown step {step}")
        cmd = STEPS[step]
        print(f"RUN step {step}: " + " ".join(cmd), flush=True)
        subprocess.run(cmd, cwd=HERE, check=True)
    print("done", flush=True)


if __name__ == "__main__":
    main()
