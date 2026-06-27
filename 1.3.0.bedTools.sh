#!/bin/bash

samples=`ls /mnt/data/yvzeng/mouseDRS/alignment/ONT | grep -v "old"`
bamPath="/mnt/data/yvzeng/mouseDRS/alignment/ONT/"
ref="/mnt/data/yvzeng/mouseDRS/data/transcriptCoverage/isoforms.bed12"
outPath="/mnt/data/yvzeng/mouseDRS/data/transcriptCoverage/coverage/"
coverageFileProcess="/mnt/data/yvzeng/mouseDRS/script/transcriptCoverage/coverageFileProcess.R"
transcript_len="/mnt/data/yvzeng/mouseDRS/data/transcriptCoverage/transcript_len.RDS"

for i in $samples
do
	bedtools intersect -split -wo -s -bed -a ${bamPath}/${i}/${i}.bam -b ${ref} | awk -v OFS="\t" '{print $4,$16,$25}' > ${outPath}/${i}.bed
	Rscript ${coverageFileProcess} -c ${outPath}/${i}.bed -l ${transcript_len} -o ${outPath} -n ${i}.RDS
	rm ${outPath}/${i}.bed
done
