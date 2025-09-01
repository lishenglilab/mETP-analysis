#!/bin/bash

sample=`ls`
gdir='index'
file_gtf='gencode.vM29.primary_assembly.annotation.gtf'
dir_fq=`pwd`
dir_alignment='./align'
gtf_files="gtf.txt"

for i in ${sample}
do
mkdir -p ${dir_alignment}/${i}
fq1=${dir_fq}/${i}/*'_R1.fastq.gz'
fq2=${dir_fq}/${i}/*'_R2.fastq.gz'
STAR --twopassMode Basic --twopass1readsN -1 --runThreadN 5 --genomeDir ${gdir} --readFilesIn ${fq1} ${fq2} --readFilesCommand zcat \
	--sjdbGTFfile ${file_gtf} --outFilterType BySJout --outFilterMultimapNmax 20 --alignSJoverhangMin 8 --alignSJDBoverhangMin 1 \
	--outFilterMismatchNmax 999 --outFilterMismatchNoverReadLmax 0.04 --alignIntronMin 20 --alignIntronMax 1000000 --alignMatesGapMax 1000000 \
	--outFileNamePrefix ${dir_alignment}/${i}/${i}'_alignment' --outSAMtype BAM SortedByCoordinate --limitBAMsortRAM 79711714937
stringtie ${dir_alignment}/${i}/*_alignmentAligned.sortedByCoord.out.bam -p 10 -o ${dir_alignment}/${i}/${i}'_stringtie.gtf' -G ${file_gtf}
done

stringtie --merge -p 10 -o ${dir_alignment}/stringtie_merge.gtf -G ${file_gtf} ${gtf_files}
stringtie -p 10 -G ${dir_alignment}/stringtie_merge.gtf -b $ballgown_out_dir -e -o ${dir_alignment} ${dir_alignment}/*/*_alignmentAligned.sortedByCoord.out.bam
