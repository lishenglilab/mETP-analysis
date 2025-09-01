#!/bin/bash
ref_fa="/dssg/home/acct-medlsl/medlsl-user1/reference/mouseDRS/isoforms.fa"
samples=`ls`

for i in $samples
do
fast5_dir="/dssg/home/acct-medlsl/medlsl-user1/Project/mouseDRS/data/singleFast5"/${i}
tombo resquiggle --ignore-read-locks --overwrite ${fast5_dir} ${ref_fa} --processes 4 --num-most-common-errors 5
done
