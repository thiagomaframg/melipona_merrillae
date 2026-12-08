#!/bin/bash
# Grade de parâmetros do hifiasm (--ont -l 3), sempre reaproveitando ec.bin/ovlp.*.bin de 06_montagem_prelim
# (confirmado: --hom-cov não altera correção/overlaps; resultado byte a byte idêntico com e sem reuso).
# Baseline: 34_hifiasm_homcov62 (--hom-cov 62): primário 1,41 Gb, N50 1,18 Mb, BUSCO D 72,8%, 1,84 cópias/gene.
# Sequencial (cada hifiasm usa ~65 GB de RAM): hifiasm -> stats -> BUSCO no primário -> próxima.
# Resultados: 37_grade/<nome>/ ; resumo em 37_grade/resumo.tsv
set -uo pipefail
P=~/projetos/asf/seminigra
W=$P/37_grade; mkdir -p $W
READS=$P/02_trim/ont/ONT_clean.q25.l1000.fq.gz
# nome | opções extras do hifiasm
RUNS=(
  "A_hc62_nhap6|--hom-cov 62 --n-hap 6"
  "B_hc62_s040|--hom-cov 62 -s 0.4"
  "C_hc62_nhap6_s040|--hom-cov 62 --n-hap 6 -s 0.4"
  "D_hc100_nhap6|--hom-cov 100 --n-hap 6"
)
[ -s $W/resumo.tsv ] || printf "run\topcoes\tprim_Gb\tcontigs\tN50\tBUSCO_C\tBUSCO_S\tBUSCO_D\n" > $W/resumo.tsv
source ~/bin/anaconda3/etc/profile.d/conda.sh
for R in "${RUNS[@]}"; do
  N=${R%%|*}; OPT=${R#*|}
  mkdir -p $W/$N && cd $W/$N
  if [ ! -s ont_q25.bp.p_ctg.fa ]; then
    echo "$(date) [$N] hifiasm $OPT"
    for b in ec.bin ovlp.source.bin ovlp.reverse.bin; do ln -sf $P/06_montagem_prelim/ont_q25.$b ont_q25.$b; done
    hifiasm --ont -t 48 -l 3 $OPT -o ont_q25 $READS > hifiasm.log 2>&1 || { echo "$(date) [$N] hifiasm FALHOU"; continue; }
    for g in ont_q25.bp.p_ctg ont_q25.bp.hap1.p_ctg ont_q25.bp.hap2.p_ctg; do [[ -f $g.gfa ]] && awk '/^S/{print ">"$2"\n"$3}' $g.gfa > $g.fa; done
    # libera espaço: GFAs grandes de unitigs não são necessários
    rm -f ont_q25.bp.p_utg.gfa ont_q25.bp.r_utg.gfa
  fi
  grep -E "homozygous read coverage|purge duplication|coverage range" hifiasm.log | head -3
  ST=$(seqkit stats -T -j 8 ont_q25.bp.p_ctg.fa | tail -1)
  GB=$(echo "$ST" | awk -F'\t' '{printf "%.2f",$5/1e9}'); NC=$(echo "$ST" | cut -f4)
  N50=$(seqkit stats -a -T -j 8 ont_q25.bp.p_ctg.fa | tail -1 | cut -f13)
  echo "$(date) [$N] primário ${GB} Gb, ${NC} contigs, N50 ${N50}; BUSCO"
  if [ ! -s busco/short_summary.specific.hymenoptera_odb12.p_ctg.txt ]; then
    conda activate busco; mkdir -p busco && cd busco
    busco -i ../ont_q25.bp.p_ctg.fa -l hymenoptera_odb12 -m genome -c 24 --offline --download_path /data/busco_downloads -o p_ctg -f > busco.log 2>&1
    conda deactivate; cd ..
    cp busco/p_ctg/short_summary.specific.hymenoptera_odb12.p_ctg.txt busco/ 2>/dev/null
  fi
  LN=$(grep -m1 "C:" busco/short_summary.specific.hymenoptera_odb12.p_ctg.txt)
  C=$(echo "$LN" | sed -E 's/.*C:([0-9.]+)%.*/\1/'); S=$(echo "$LN" | sed -E 's/.*S:([0-9.]+)%.*/\1/'); D=$(echo "$LN" | sed -E 's/.*D:([0-9.]+)%.*/\1/')
  printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" "$N" "$OPT" "$GB" "$NC" "$N50" "$C" "$S" "$D" >> $W/resumo.tsv
  echo "$(date) [$N] ok: C=$C S=$S D=$D"
done
echo "grade ok"; column -t -s$'\t' $W/resumo.tsv
