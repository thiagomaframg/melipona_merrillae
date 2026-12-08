#!/usr/bin/env bash
set -euo pipefail
P=$HOME/projetos/asf/seminigra; cd $P
fastqc -t 8 --memory 2048 --noextract -o 03_qc_trim/rna 02_trim/rna/*.fq.gz
fastqc -t 2 --memory 2048 --noextract -o 03_qc_trim/hic 02_trim/hic/*.fq.gz
for t in rna hic; do ~/venvs/multiqc/bin/multiqc -f -q -n multiqc_$t -o 03_qc_trim/$t 03_qc_trim/$t 02_trim/$t; done
