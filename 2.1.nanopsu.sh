#!/bin/bash
# Historical caller recipe. See docs/historical-recipes.md.
# Run only from a disposable working copy of the historical directory layout.
if [ "${METP_HISTORICAL_SCRATCH:-}" != "$(pwd -P)" ]; then
    echo "Set METP_HISTORICAL_SCRATCH to the absolute path of the current scratch directory." >&2
    exit 1
fi
ref_tr_fa="isoforms.fa"
samples=`ls`
fq_path=`pwd`

for i in ${samples}
do
cd "${fq_path}/${i}" || exit 1
ln -s ${ref_tr_fa} ./
nanopsu alignment -i . -r ./$(basename "${ref_tr_fa}")
nanopsu remove_intron
nanopsu extract_features
nanopsu prediction
done
