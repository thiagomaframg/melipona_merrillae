#!/bin/bash
# Tabela comparativa: BUSCO (hymenoptera_odb12) dos purged com filtro de satélite vs -l 3 purgado (12) vs corrida 34 sem purge.
export LC_ALL=C
P=~/projetos/asf/seminigra
printf "%-34s %10s %7s %7s %7s\n" amostra tamanho_Mb C S D
row() { # nome fasta summary
  local sz C S D
  sz=$(seqkit stats -T "$2" 2>/dev/null | awk 'NR==2{printf "%.0f",$5/1e6}')
  read C S D < <(grep -oE "C:[0-9.]+%\[S:[0-9.]+%,D:[0-9.]+%" "$3" | sed -E 's/C:([0-9.]+)%\[S:([0-9.]+)%,D:([0-9.]+)%/\1 \2 \3/')
  printf "%-34s %10s %7s %7s %7s\n" "$1" "${sz:-?}" "${C:-?}" "${S:-?}" "${D:-?}"
}
S=short_summary.specific.hymenoptera_odb12
row "34 p_ctg sem purge"        $P/34_hifiasm_homcov62/ont_q25.bp.p_ctg.fa  $P/34_hifiasm_homcov62/busco/p_ctg_hym12/$S.p_ctg_hym12.txt
row "-l 3 purgado (12_purge_dups)" $P/12_purge_dups/purged.fa               $P/12_purge_dups/busco/purged_hym12/$S.purged_hym12.txt
for N in p_ctg hap1 hap2; do
  row "37 $N purge+filtro sat" $P/37_purge_sat_homcov62/$N/purged.fa $P/37_purge_sat_homcov62/$N/busco/purged_hym12/$S.purged_hym12.txt
done
