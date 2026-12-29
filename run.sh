set -eu
python3 -B verify.py
SYMPY_GROUND_TYPES=python python3 -B independent.py
python3 -B controls.py
