#!/usr/bin/env bash
# NanoPlot nas reads ONT: raw e clean (arquivos do fornecedor)
set -euo pipefail
P=$HOME/projetos/asf/seminigra
source $HOME/bin/anaconda3/etc/profile.d/conda.sh
conda activate ont_trim
for t in clean raw; do
  NanoPlot -t 12 --fastq $P/00_dados/ont/ONT_$t.fq.gz --tsv_stats --N50 --loglength \
     -o $P/01_qc_bruto/ont/nanoplot_$t -p ONT_${t}_ 
done
