#!/bin/bash
P=~/projetos/asf/seminigra; cd $P
while kill -0 $(cat logs/09_pid) 2>/dev/null; do sleep 30; done
if [[ -s 09_montagem_l3/ont_q25.bp.p_ctg.fa ]]; then bash scripts/10_busco_l3.sh > logs/10_busco_l3.log 2>&1; echo "busco ok"; else echo "hifiasm falhou: sem p_ctg.fa"; fi
