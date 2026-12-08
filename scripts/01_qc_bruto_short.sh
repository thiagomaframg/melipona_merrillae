#!/usr/bin/env bash
# FastQC nas reads curtas (RNA e HiC): rawdata (bruto) e good (filtrado pelo fornecedor)
set -euo pipefail
P=$HOME/projetos/asf/seminigra
mkdir -p $P/01_qc_bruto/rna $P/01_qc_bruto/hic
fastqc -t 16 --memory 2048 --noextract -o $P/01_qc_bruto/rna $P/00_dados/rna/*.fq.gz
fastqc -t 4  --memory 2048 --noextract -o $P/01_qc_bruto/hic $P/00_dados/hic/*.fq.gz
~/venvs/multiqc/bin/multiqc -f -n multiqc_rna -o $P/01_qc_bruto/rna $P/01_qc_bruto/rna
~/venvs/multiqc/bin/multiqc -f -n multiqc_hic -o $P/01_qc_bruto/hic $P/01_qc_bruto/hic
