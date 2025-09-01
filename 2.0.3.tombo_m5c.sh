#!/bin/bash

samples=`ls`
ref_fa="/dssg/home/acct-medlsl/medlsl-user1/reference/mouseDRS/isoforms.fa"

for i in ${samples}
do
fast5_dir="/dssg/home/acct-medlsl/medlsl-user1/Project/mouseDRS/data/singleFast5"/${i}
out_dir="/dssg/home/acct-medlsl/medlsl-user1/Project/mouseDRS/data/m5c/"${i}
out_name=${out_dir}/m5c_result
stat_file=${out_name}.5mC.tombo.stats
mkdir -p ${out_dir}
tombo detect_modifications alternative_model --fast5-basedirs ${fast5_dir} --statistics-file-basename ${out_name} --alternate-bases 5mC --processes 4
tombo text_output browser_files --fast5-basedirs ${fast5_dir} --statistics-filename ${stat_file} --genome-fasta ${ref_fa} --file-types coverage statistic fraction --browser-file-basename ${out_dir}/m5c
done
