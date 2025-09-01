#!/bin/bash

samples=`ls`
ref_fa="/dssg/home/acct-medlsl/medlsl-user1/reference/mouseDRS/isoforms.fa"
cDNA_MINES="/dssg/home/acct-medlsl/medlsl-user1/slurm/DRS/pythonScript/cDNA_MINES.py"


for i in ${samples}
do
fast5_dir="/dssg/home/acct-medlsl/medlsl-user1/Project/mouseDRS/data/singleFast5"/${i}
out_dir="/dssg/home/acct-medlsl/medlsl-user1/Project/mouseDRS/data/m6a/"${i}
out_name=${out_dir}/m6a
stat_file=${out_name}.tombo.stats
mkdir -p ${out_dir}
tombo detect_modifications de_novo --fast5-basedirs ${fast5_dir} --statistics-file-basename ${out_name} --processes 4
tombo text_output browser_files --fast5-basedirs ${fast5_dir} --statistics-filename ${stat_file} --genome-fasta ${ref_fa} --file-types coverage fraction --browser-file-basename ${out_dir}/m6a_result
cov=${out_dir}"/m6a_result.coverage.plus.bedgraph"
frac=${out_dir}"/m6a_result.fraction_modified_reads.plus.wig"
frac_bed=${out_dir}"/m6a_result.fraction_modified_reads.plus.wig.bed"
out_file=${out_dir}"/m6A_output.bed"
mod="/dssg/home/acct-medlsl/medlsl-user1/slurm/DRS/pythonScript/MINES-master/Final_Models/names.txt"
wig2bed < ${frac} > ${frac_bed}
python ${cDNA_MINES} --ref ${ref_fa} --coverage ${cov} --fraction_modified ${frac_bed} --output ${out_file} --kmer_models ${mod}
done
