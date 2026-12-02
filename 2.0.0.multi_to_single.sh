#!/bin/bash
# Historical reference recipe. Paths are relative to a prepared scratch tree.
# See docs/historical-recipes.md for prerequisites and authority.

samples=`ls`
samplePath=${1:?Usage: bash 2.0.0.multi_to_single.sh FAST5_ROOT}
outPath="data/singleFast5"

for i in ${samples}
do
mkdir -p ${outPath}/${i}
multi_to_single_fast5 -i "${samplePath}/${i}/fast5_pass/" -s ${outPath}/${i} -t 2
done
