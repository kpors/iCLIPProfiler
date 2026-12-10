#!/usr/bin/env bash
# Run the small test from a fresh clone (no downloads needed), then check the outputs.
#   conda activate iclipprofiler
#   bash test/run_test.sh
# Takes about 3-10 minutes with 4 cores and 4 GB memory.
set -euo pipefail
cd "$(dirname "$0")/.."
export ICLIP_CONFIG=test/config.test.yaml
cores=${CORES:-4}

python samplesheet.py test/Sample_info_test.txt test/data_small/reads

gwf -b local workers -n "$cores" > test/workers.log 2>&1 &
workers=$!
trap 'kill $workers 2>/dev/null || true' EXIT
sleep 5

gwf -b local run
# Wait until nothing is queued or running any more
while true; do
    status=$(gwf -b local status 2>/dev/null || true)
    if ! grep -qE 'running|submitted' <<< "$status"; then break; fi
    sleep 20
done
gwf -b local status
if grep -qE 'failed|shouldrun' <<< "$status"; then
    echo "Some targets failed. See: gwf -b local logs -e <target>"
    exit 1
fi
bash test/check_outputs.sh
