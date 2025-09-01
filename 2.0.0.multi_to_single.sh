#!/bin/bash

samples=`ls`
samplePath="/dssg/home/acct-medlsl/medlsl-user1/Project/mouseDRS/data/BN210906SH02S16N1-22/fast5"
outPath="/dssg/home/acct-medlsl/medlsl-user1/Project/mouseDRS/data/singleFast5"

for i in ${samples}
do
mkdir -p ${outPath}/${i}
multi_to_single_fast5 -i ${samplePath}/${i}/fast5_pass/ -s ${outPath}/${i} -t 2
done
