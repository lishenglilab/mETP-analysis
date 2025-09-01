#!/bin/bash

python proteinAnalysis.py generateReference -g ~/Project/mouseDRS/data/refPep/Pep/gencode/gencode.vM29.primary_assembly.annotation.gtf -f ~/Project/mouseDRS/data/refPep/Pep/gencode/GRCm39.primary_assembly.genomeV29.fa -t 36
python proteinAnalysis.py removeHomo -r ~/Project/mouseDRS/data/refPep/Pep/gencode/ORF_no_redundancy.fa -f ~/Project/mouseDRS/data/refPep/Pep/gencode/uniprot.fa -t 36
cat /home/yvzeng/Project/mouseDRS/data/refPep/Pep/gencode/ORF_unmatch_ref.fa /home/yvzeng/Project/mouseDRS/data/refPep/Pep/uniprot_sprot_mouse.fasta > /home/yvzeng/Project/mouseDRS/data/refPep/Pep/gencode/gencode_Pep_unipro.fa


