#!/bin/bash
# Historical reference recipe. Paths are relative to a prepared scratch tree.
# See docs/historical-recipes.md for prerequisites and authority.
# Run only from a disposable working copy of the historical directory layout.
if [ "${METP_HISTORICAL_SCRATCH:-}" != "$(pwd -P)" ]; then
    echo "Set METP_HISTORICAL_SCRATCH to the absolute path of the current scratch directory." >&2
    exit 1
fi
ref_fa="reference/isoforms.fa"
samples=`ls`

for i in $samples
do
fast5_dir="data/singleFast5"/${i}
tombo resquiggle --ignore-read-locks --overwrite ${fast5_dir} ${ref_fa} --processes 4 --num-most-common-errors 5
done
