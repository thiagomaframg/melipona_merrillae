#!/bin/bash
# NextDenovo modo hifi com reads <=30 kb (descarta as mais longas). O 25_nextdenovo_hifi travou 2x (deterministico) em
# nextcorrect.py: "stack smashing detected" + deadlock; hipotese: estouro de buffer em reads longas (ONT max 76 kb). Hipotese NAO confirmada.
set -euo pipefail
P=~/projetos/asf/seminigra
W=$P/27_nextdenovo_hifi_f30k
mkdir -p $W && cd $W
IN=$P/02_trim/ont/ONT_clean.q25.l1000.fa.gz
OUT=$W/ONT_q25_max30k.fa.gz
if [ ! -s $OUT ]; then
  seqkit seq -j 8 -M 30000 $IN | pigz -p 8 -1 > $OUT.tmp && mv $OUT.tmp $OUT
  seqkit stats -j 8 $IN $OUT > $W/filtro_stats.txt
fi
echo $OUT > input.fofn
cat > run.cfg <<CFG
[General]
job_type = local
job_prefix = nd_f30k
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
echo "nextdenovo hifi f30k ok"
