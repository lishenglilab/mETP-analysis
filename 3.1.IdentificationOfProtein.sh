#!/bin/bash

Rscript 2.split_fasta.R -i ~/Project/mouseDRS/data/refPep/RNA/isoforms.fa -s 20 -o ~/Project/mouseDRS/data/refPep/RNA/split/transcript
for i in `seq 1 20`; do { python 1.ORF_generate.py -i /home/yvzeng/Project/mouseDRS/data/refPep/RNA/split/transcript/isoforms_${i}.fa -o /home/yvzeng/Project/mouseDRS/data/refPep/RNA/split/ORF/ -p ORF_${i}; }& done
cat /home/yvzeng/Project/mouseDRS/data/refPep/RNA/split/ORF/ORF_* > /home/yvzeng/Project/mouseDRS/data/refPep/Pep/ONT/ORF.fa
python 4.remove_ORF_redanduncy.py -i /home/yvzeng/Project/mouseDRS/data/refPep/Pep/ONT/ORF.fa -o /home/yvzeng/Project/mouseDRS/data/refPep/Pep/ONT
python proteinAnalysis.py removeHomo -r /home/yvzeng/Project/mouseDRS/data/refPep/Pep/ONT/ORF_no_redundancy.fa -f /home/yvzeng/Project/mouseDRS/data/refPep/Pep/uniprot.fa -t 10
