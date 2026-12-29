set -eu
cd "$(dirname "$0")"
python3 -B threshold.py
python3 -B certify.py
python3 -B replay.py
