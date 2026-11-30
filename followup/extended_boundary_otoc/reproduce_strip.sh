#!/bin/sh
# Rebuild the full-strip bilinear measurements and the independent spectral calibration.
set -eu
cd "$(dirname "$0")"
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python_executable=${PYTHON:-python3}
mkdir -p data

run_strip() {
    table=$1
    mass=$2
    width=$3
    nx=$4
    ny=$5
    twist=$6
    shift 6
    "$python_executable" strip.py --out "data/strip_${table}.csv" \
        --mass "$mass" --width "$width" --nx "$nx" --ny "$ny" --twist "$twist" \
        --forms nearest matched "$@"
}

# Physical ensemble and variations in geometry, representative, direction and grid.
run_strip physical -1 2 64 4096 .281 --powers 1 --lengths 8 16 32 64 96 128 --ks 1 --rays aligned opposite static fixed early late
run_strip aspects -1 2 64 4096 .281 --powers 1 --lengths 32 64 128 --ks 2 4 --rays aligned opposite
run_strip reflected -1 2 64 6144 .719 --reflect --powers 1 --lengths 16 32 64 128 --ks 1 --rays aligned opposite
run_strip trivial 2.5 2 64 4096 .281 --powers 1 --lengths 16 32 64 128 --ks 1 --rays aligned opposite
run_strip regular -1.5 2 64 6144 .281 --powers 1 8 --lengths 32 64 128 --ks 1 --rays aligned opposite
run_strip width4 -1 4 64 6144 .281 --powers 1 8 --lengths 16 32 64 128 --ks 1 --rays aligned opposite
run_strip long -1 2 80 8192 .419 --powers 1 --lengths 64 128 256 384 --ks 1 --rays aligned opposite
run_strip long_check -1 2 96 16384 .151 --powers 1 --lengths 256 384 --ks 1 --rays aligned opposite

# Cooled states, matched thermal lengths and the signed arrival-time sweep.
run_strip cooling -1 2 64 8192 .281 --powers 2 4 8 16 32 --lengths 32 64 128 256 --ks 1 --rays aligned
run_strip cooling_short -1 2 64 4096 .281 --powers 2 --lengths 16 --ks 1 --rays aligned
run_strip cooling_long -1 2 80 8192 .417 --powers 16 32 64 --lengths 384 512 --ks 1 --rays aligned
run_strip cooling_check -1 2 96 12288 .133 --powers 32 64 --lengths 512 --ks 1 --rays aligned opposite
run_strip mesh_check -1 2 96 12288 .137 --powers 1 8 32 --lengths 64 128 256 --ks 1 --rays aligned opposite
run_strip sweep -1 2 64 6144 .281 --powers 1 32 --lengths 64 128 --ks 1 --sweep

"$python_executable" spectral.py
# The summary tables and combined figure also use the archived CFT and packet measurements.
"$python_executable" analyze.py
