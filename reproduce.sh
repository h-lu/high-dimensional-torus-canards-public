#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p build/reproduction
for name in identities bridge annulus turn closure hermite jet figures revision; do
  python3 -B "checks/$name.py" > "build/reproduction/$name.txt"
  cmp "build/reproduction/$name.txt" "records/expected/$name.txt"
  echo "$name PASS"
done
python3 -B tools/curves.py >build/reproduction/curves.txt
cmp build/reproduction/curves.txt records/curve-replay.txt
echo "Curve data PASS"
