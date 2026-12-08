#!/bin/bash
P=~/projetos/asf/seminigra; cd $P
bash scripts/16_flye.sh > logs/16_flye.log 2>&1
if [[ -s 16_montagem_flye/assembly.fasta ]]; then bash scripts/17_busco_flye.sh > logs/17_busco_flye.log 2>&1; echo "busco ok" >> logs/16_flye.log; else echo "Flye falhou: sem assembly.fasta" >> logs/16_flye.log; fi
