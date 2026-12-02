#!/bin/bash
# Historical reference recipe. Paths are relative to a prepared scratch tree.
# See docs/historical-recipes.md for prerequisites and authority.

python proteinAnalysis.py generateReference -g data/refPep/Pep/gencode/gencode.vM29.primary_assembly.annotation.gtf -f data/refPep/Pep/gencode/GRCm39.primary_assembly.genomeV29.fa -t 36
python proteinAnalysis.py removeHomo -r data/refPep/Pep/gencode/ORF_no_redundancy.fa -f data/refPep/Pep/gencode/uniprot.fa -t 36
cat data/refPep/Pep/gencode/ORF_unmatch_ref.fa data/refPep/Pep/uniprot_sprot_mouse.fasta > data/refPep/Pep/gencode/gencode_Pep_unipro.fa


