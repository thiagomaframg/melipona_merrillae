#!/bin/bash
# purge_dups + BUSCO (hymenoptera_odb12) no primário e nos 2 haplótipos do hifiasm --hom-cov 62 (34_hifiasm_homcov62, corrida com reuso dos .bin).
# Sequencial (um genoma por vez) e com poucas threads, para não competir por RAM/CPU com o hifiasm 34_hifiasm_homcov62_full.
# Pico de RAM esperado (medido no purge do -l 3): ~14 GB no índice do minimap2, ~6 GB no mapeamento, ~10 GB no autoalinhamento.
# Mesmo protocolo de 11_mapeia_l3.sh / 12_purge_selfaln.sh: minimap2 -x map-ont -f 0.002; autoalinhamento -xasm5 -DP -f 0.002; purge_dups -2 -T cutoffs.
# Os cortes vêm do calcuts automático (sem edição manual); conferir calcuts.log de cada um.
set -euo pipefail
P=~/projetos/asf/seminigra
E=~/bin/anaconda3/envs/purge_dups_env/bin
MM=/opt/apps/minimap2/minimap2
T=${T:-16}
READS=$P/02_trim/ont/ONT_clean.q25.l1000.fa.gz
SRC=$P/34_hifiasm_homcov62
W=$P/35_purge_homcov62
mkdir -p $W

for N in p_ctg hap1 hap2; do
  case $N in
    p_ctg) F=$SRC/ont_q25.bp.p_ctg.fa ;;
    hap1)  F=$SRC/ont_q25.bp.hap1.p_ctg.fa ;;
    hap2)  F=$SRC/ont_q25.bp.hap2.p_ctg.fa ;;
  esac
  mkdir -p $W/$N && cd $W/$N
  if [ ! -s purged.fa ]; then
    echo "$(date) [$N] mapeando reads"
    [ -s reads.vs_asm.paf.gz ] || { $MM -x map-ont -t $T -f 0.002 -K 500m --secondary=no $F $READS 2> map.log | cut -f1-12 | gzip -1 > reads.vs_asm.paf.tmp.gz && mv reads.vs_asm.paf.tmp.gz reads.vs_asm.paf.gz; }
    echo "$(date) [$N] pbcstat/calcuts"
    $E/pbcstat reads.vs_asm.paf.gz > pbcstat.log 2>&1
    $E/calcuts PB.stat > cutoffs 2> calcuts.log
    cat calcuts.log; echo "cortes: $(cat cutoffs)"
    echo "$(date) [$N] autoalinhamento"
    $E/split_fa $F > split.fa
    [ -s split.self.paf.gz ] || { $MM -t $T -xasm5 -DP -f 0.002 split.fa split.fa 2> self.log | gzip -1 > split.self.paf.tmp.gz && mv split.self.paf.tmp.gz split.self.paf.gz; }
    echo "$(date) [$N] purge_dups"
    $E/purge_dups -2 -T cutoffs -c PB.base.cov split.self.paf.gz > dups.bed 2> purge.log
    $E/get_seqs -e dups.bed $F > /dev/null 2> getseqs.log
    ls -la purged.fa hap.fa
  fi
  echo "$(date) [$N] BUSCO"
  source ~/bin/anaconda3/etc/profile.d/conda.sh; conda activate busco
  mkdir -p busco && cd busco
  busco -i ../purged.fa -l hymenoptera_odb12 -m genome -c $T --offline --download_path /data/busco_downloads -o purged_hym12 -f > busco.log 2>&1
  conda deactivate
  echo "$(date) [$N] ok"
done
echo "purge homcov62 ok"
