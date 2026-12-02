#!/bin/bash
# Historical reference recipe. Paths are relative to a prepared scratch tree.
# See docs/historical-recipes.md for prerequisites and authority.
# Run only from a disposable working copy of the historical directory layout.
if [ "${METP_HISTORICAL_SCRATCH:-}" != "$(pwd -P)" ]; then
    echo "Set METP_HISTORICAL_SCRATCH to the absolute path of the current scratch directory." >&2
    exit 1
fi
set -o noclobber
set -o pipefail

samples=`ls alignment/ONT | grep -v "old"`
bamPath="alignment/ONT/"
ref="data/transcriptCoverage/isoforms.bed12"
outPath="data/transcriptCoverage/coverage/"
coverage_dir=$(CDPATH= cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P) || exit 1
coverageFileProcess="$coverage_dir/coverage_file_process.R"
transcript_len="data/transcriptCoverage/transcript_len.RDS"

for i in $samples
do
	if [ -e "${outPath}/${i}.bed" ] || [ -L "${outPath}/${i}.bed" ] ||
	   [ -e "${outPath}/${i}.RDS" ] || [ -L "${outPath}/${i}.RDS" ]; then
		echo "Refusing to replace existing coverage output for ${i}" >&2
		exit 1
	fi
	bedtools intersect -split -wo -s -bed -a ${bamPath}/${i}/${i}.bam -b ${ref} | awk -v OFS="\t" '{print $4,$16,$25}' > "${outPath}/${i}.bed" || exit 1
	Rscript "$coverageFileProcess" -c "${outPath}/${i}.bed" -l "${transcript_len}" -o "${outPath}" -n "${i}.RDS" || exit 1
	rm -- "${outPath}/${i}.bed"
done
