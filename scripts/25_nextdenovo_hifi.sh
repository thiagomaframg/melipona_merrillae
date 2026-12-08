#!/bin/bash
# NextDenovo 2.5.2 em modo hifi (SEM correção) sobre ONT >=Q25 (38 Gb). Alternativa barata ao modo ont (24_nextdenovo),
# que estourou a memória 3x (minimap2-nd 27-55+ GB/tarefa e crescendo; doc: 32-64 GB por parallel_jobs).
# parallel_jobs=1 e -t 24 para caber. nextgraph padrão (-a 1): sem -A (que adiciona contigs alternativos).
# Comparar com Flye: 18_flye (N50 249 kb), 21_flye_todas (557 Mb, N50 155 kb).
set -euo pipefail
P=~/projetos/asf/seminigra
W=$P/25_nextdenovo_hifi
mkdir -p $W && cd $W
ls $P/02_trim/ont/ONT_clean.q25.l1000.fq.gz > input.fofn
cat > run.cfg <<CFG
[General]
job_type = local
job_prefix = nd_hifi
task = assemble
rewrite = yes
deltmp = yes
parallel_jobs = 1
input_type = raw
read_type = hifi
input_fofn = $W/input.fofn
workdir = $W/rundir

[correct_option]
read_cutoff = 1k
genome_size = 833m
sort_options = -m 20g -t 8
minimap2_options_raw = -t 24
pa_correction = 1
correction_options = -p 8

[assemble_option]
minimap2_options_cns = -t 24 -k17 -w17
minimap2_options_map = -t 24
nextgraph_options = -a 1
CFG
/opt/apps/NextDenovo/nextDenovo run.cfg
echo "nextdenovo hifi ok"
