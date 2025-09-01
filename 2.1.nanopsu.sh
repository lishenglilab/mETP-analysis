#!/bin/bash
ref_tr_fa="isoforms.fa"
samples=`ls`
fq_path=`pwd`

for i in ${samples}
do
cd ${fq_path}/${i}
ln -s ${ref_tr_fa} ./
nanopsu alignment -i . -r ./\$(basename "${ref_tr_fa}")
nanopsu remove_intron
nanopsu extract_features
nanopsu prediction
done
