#!/bin/bash

ref_fa="GRCm39.primary_assembly.genome.fa"
ref_gtf="gencode.vM29.primary_assembly.annotation.gtf"
samples="ls"
outpath=`pwd`
manifest="manifest.txt"

for i in $samples
do
flair align -g ${ref_fa} -o ${outpath}/${i} -t 20 -r ${i}
done

cat ${outpath}/*/*.bed > ./merge.bed
flair correct -q ./merge.bed -f ${ref_gtf} -g ${ref_fa} --output ${outpath}/flair --threads 20
flair collapse -g ${ref_fa} -q ${query_bed} --gtf ${ref_gtf} -r ${samples} --output ${outpath}/isoforms --threads 36
flair quantify -r ${manifest} -i ${outpath}/isoforms.fa --output ${outpath}/flair_quantify --threads 36 --tpm --temp_dir ${outpath} --sample_id_only 
