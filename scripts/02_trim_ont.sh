#!/usr/bin/env bash
# ONT: ATENÇÃO, o arquivo "clean" do fornecedor NÃO está sem adaptadores: em amostra de 100 mil leituras
# (2026-11-29), 76% têm o adaptador nos primeiros 100 pb (bruto 74%; filtrado Q25 86%). A nota anterior (~0,13%)
# estava errada. Este script não corta adaptadores; ver 53_triagem_contaminantes/RESUMO.md.
# Filtro leve: Q>=10 e comprimento >=1 kb (97x -> cobertura ainda alta p/ genoma de 833 Mb).
set -euo pipefail
P=$HOME/projetos/asf/seminigra; cd $P
source $HOME/bin/anaconda3/etc/profile.d/conda.sh; conda activate ont_trim
zcat 00_dados/ont/ONT_clean.fq.gz | chopper -q 10 -l 1000 --threads 16 | pigz -p 16 > 02_trim/ont/ONT_clean.q10.l1000.fq.gz
conda activate ont_trim
NanoPlot -t 12 --fastq 02_trim/ont/ONT_clean.q10.l1000.fq.gz --tsv_stats --N50 --loglength -o 03_qc_trim/ont -p ONT_q10l1000_
