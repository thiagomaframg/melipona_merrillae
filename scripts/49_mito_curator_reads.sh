#!/bin/bash
# Recruta, de TODAS as leituras ONT (00_dados/ont/ONT_clean.fq.gz), as que alinham à v4 do mitogenoma (parte única,
# sem a repetição) com >=1 kb alinhado (PAF aproximado, sem -c; sem filtro de identidade). Pega organela e parte das cópias nucleares; o MitoCurator separa
# depois (filtro tblastn / NUMT). Entrada do MitoCurator: 13_mitocurator/reads/ont_mito.fq.gz.
# Uso: setsid nohup bash scripts/49_com_guard.sh scripts/49_mito_curator_reads.sh > logs/49_mito_curator_reads.log 2>&1 &
set -euo pipefail
P=~/projetos/asf/seminigra; W=$P/49_mitocondria; O=$W/13_mitocurator
MM=/opt/apps/minimap2/minimap2
T=${T:-14}
mkdir -p $O/reads $O/entrada; cd $O/reads
cp $W/10_final/Mmer_mitogenoma_v4.fasta $O/entrada/
cp $W/09_anotacao/parte_unica.fa v4_x2.fa   # parte única (sem a repetição): com a região controle o minimap2 fica ~10x mais lento
pigz -dc $P/00_dados/ont/ONT_clean.fq.gz \
  | $MM -x map-ont -t $T -K 200M --secondary=no v4_x2.fa - 2> mm.log > aln.paf
awk '$11>=1000{print $1}' aln.paf | sort -u > ids.txt
echo "$(date '+%F %T') reads recrutadas: $(wc -l < ids.txt)"
pigz -dc $P/00_dados/ont/ONT_clean.fq.gz | seqkit grep -j 4 -f ids.txt 2> seqkit.log | pigz -p 4 > ont_mito.fq.gz
seqkit stats -a -T ont_mito.fq.gz > ont_mito.stats.tsv
cat ont_mito.stats.tsv
echo "49 mito curator reads ok"
