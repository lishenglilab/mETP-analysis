#!/bin/bash
# Historical reference recipe. Paths are relative to a prepared scratch tree.
# See docs/historical-recipes.md for prerequisites and authority.

Rscript 2.split_fasta.R -i data/refPep/RNA/isoforms.fa -s 20 -o data/refPep/RNA/split/transcript
for i in `seq 1 20`; do { python 1.ORF_generate.py -i data/refPep/RNA/split/transcript/isoforms_${i}.fa -o data/refPep/RNA/split/ORF/ -p ORF_${i}; }& done
cat data/refPep/RNA/split/ORF/ORF_* > data/refPep/Pep/ONT/ORF.fa
python 4.remove_ORF_redanduncy.py -i data/refPep/Pep/ONT/ORF.fa -o data/refPep/Pep/ONT
python proteinAnalysis.py removeHomo -r data/refPep/Pep/ONT/ORF_no_redundancy.fa -f data/refPep/Pep/uniprot.fa -t 10
