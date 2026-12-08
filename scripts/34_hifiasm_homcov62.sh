#!/bin/bash
# hifiasm --ont -l 3 com --hom-cov 62 fixo (cobertura haploide por k-mer ~62x; BUSCO cópia única 65x).
# Hipótese: o ONT é pool de ~6 haplótipos; o hifiasm inferiu hom-cov 9 (-l 0) / 20 (-l 3), isto é, ~1 haplótipo (62/6 ≈ 10x),
# e por isso separa haplótipos em vez de colapsar (BUSCO D 90%). Com 62 o "homozigoto" passa a ser todos os haplótipos juntos.
# Risco: unitigs de ~10-20x podem ser descartados como lixo. Comparar com 09_montagem_l3 (primário 1,72 Gb, N50 961 kb, D 90,2%).
#
# REUSE=1 (padrão): reaproveita ec.bin/ovlp.*.bin da corrida -l 0 (06_montagem_prelim) por symlink, como em 09 e 15 (~30 min).
#   Ressalva: a correção de erros foi feita com o hom-cov inferido na época; se o --hom-cov influenciar a etapa de correção,
#   só REUSE=0 reflete o parâmetro de ponta a ponta (refaz correção e overlaps: ~4h40, pico ~66 GB RAM).
# Uso: scripts/34_hifiasm_homcov62.sh            # REUSE=1
#      REUSE=0 scripts/34_hifiasm_homcov62.sh    # do zero (usa outra pasta, 34_hifiasm_homcov62_full)
# HOMCOV=NN altera o valor (ex.: HOMCOV=15 como controle).
set -euo pipefail
P=~/projetos/asf/seminigra
REUSE=${REUSE:-1}
HOMCOV=${HOMCOV:-62}
W=$P/34_hifiasm_homcov${HOMCOV}; [ "$REUSE" = 0 ] && W=${W}_full
mkdir -p $W && cd $W
if [ "$REUSE" = 1 ]; then
  for b in ec.bin ovlp.source.bin ovlp.reverse.bin; do ln -sf $P/06_montagem_prelim/ont_q25.$b ont_q25.$b; done
fi
hifiasm --ont -t 48 -l 3 --hom-cov $HOMCOV -o ont_q25 $P/02_trim/ont/ONT_clean.q25.l1000.fq.gz
for g in ont_q25.bp.p_ctg ont_q25.bp.hap1.p_ctg ont_q25.bp.hap2.p_ctg; do [[ -f $g.gfa ]] && awk '/^S/{print ">"$2"\n"$3}' $g.gfa > $g.fa; done
echo "hifiasm homcov${HOMCOV} ok"
