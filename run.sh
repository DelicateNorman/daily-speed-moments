set -eu
cd "$(dirname "$0")"
python3 -B clip_bound.py
python3 -B sturm.py
python3 -B exact.py
python3 -B constants.py
python3 -B trace.py
