#!/bin/bash
# NextDenovo 2.5.2 (correção + montagem) em ONT >=Q25 (38 Gb, ~46x de 833 Mb). Montagem colapsada (pool de haplótipos).
# 1ª tentativa (parallel_jobs=4, seed_cutfiles=3) usou ~180 GB (minimap2-nd 27-55 GB cada) e foi abortada pelo guard.
# 3a tentativa (2026-11-20): parallel_jobs=1, -t 16, pa_correction=2, guard 10 GB (pedido do usuario). Antes: seed_cutfiles=6 (índice menor por tarefa), parallel_jobs=2 (3 acionou o guard de 40 GB em 1 min; 27 tarefas de alinhamento). Comparar com Flye: 18_flye (N50 249 kb), 21_flye_todas (557 Mb, N50 155 kb). Recursos: ~32 threads (máquina compartilhada).
set -euo pipefail
P=~/projetos/asf/seminigra
W=$P/24_nextdenovo
mkdir -p $W && cd $W
ls $P/02_trim/ont/ONT_clean.q25.l1000.fq.gz > input.fofn
cat > run.cfg <<CFG
[General]
job_type = local
job_prefix = nd_seminigra
task = all
rewrite = yes
deltmp = yes
parallel_jobs = 1
input_type = raw
read_type = ont
input_fofn = $W/input.fofn
workdir = $W/rundir

[correct_option]
read_cutoff = 1k
genome_size = 833m
seed_depth = 45
sort_options = -m 20g -t 8
minimap2_options_raw = -t 16
pa_correction = 2
seed_cutfiles = 6
correction_options = -p 8

[assemble_option]
minimap2_options_cns = -t 16
minimap2_options_map = -t 16
nextgraph_options = -a 1
CFG
/opt/apps/NextDenovo/nextDenovo run.cfg
echo "nextdenovo ok"
