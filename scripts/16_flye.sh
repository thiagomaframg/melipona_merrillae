#!/bin/bash
# Flye --nano-hq em ONT Q25 (mesmo input do hifiasm), genoma 833 Mb, colapso de haplótipos padrão, sem scaffolding.
# Só inicia quando o hifiasm Hi-C (PID em logs/15_pid) terminar E MemAvailable >= MIN_START GB.
set -euo pipefail
P=~/projetos/asf/seminigra; cd $P
MIN_START=${MIN_START:-100}   # GB livres para iniciar
MIN_KILL=${MIN_KILL:-15}      # guard_mem: mata o Flye se MemAvailable cair abaixo disso
while kill -0 $(cat logs/15_pid) 2>/dev/null; do sleep 60; done
while (( $(awk '/MemAvailable/{printf "%d",$2/1048576}' /proc/meminfo) < MIN_START )); do sleep 60; done
echo "$(date) iniciando Flye (MemAvailable ok)"
mkdir -p 16_montagem_flye
# --resume permite retomar se for morto pelo guard e relançado
RESUME=""; [[ -d 16_montagem_flye/00-assembly || -d 16_montagem_flye/10-consensus ]] && RESUME="--resume"
flye --nano-hq 02_trim/ont/ONT_clean.q25.l1000.fq.gz --genome-size 833m \
     --threads 32 --out-dir 16_montagem_flye $RESUME &
FPID=$!
bash scripts/guard_mem.sh $FPID $MIN_KILL >> logs/guard_mem.log 2>&1 &
wait $FPID
echo "$(date) Flye ok"
seqkit stats -a 16_montagem_flye/assembly.fasta > 16_montagem_flye/stats.txt
cat 16_montagem_flye/stats.txt
