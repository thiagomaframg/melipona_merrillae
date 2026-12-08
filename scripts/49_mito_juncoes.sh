#!/bin/bash
# Apoio de leituras às junções mito/flanco de loci escolhidos: leituras recrutadas (amostra parcial) contra
# a região locus +/-15 kb; conta alinhamentos que atravessam cada junção com >=1 kb de cada lado e de <= 0,02.
# Uso: bash scripts/49_com_guard.sh scripts/49_mito_juncoes.sh
set -euo pipefail
P=~/projetos/asf/seminigra; W=$P/49_mitocondria; O=$W/04_casos
MM=/opt/apps/minimap2/minimap2; ST=~/bin/anaconda3/envs/busco/bin/samtools
T=${T:-4}
LOCI=${LOCI:-"ptg000622l.L5 hap_ptg000071l.L3 ptg000904l.L3 ptg000057l.L2 ptg000259l.L11 ptg000129l.L16"}
cd $O
: > regioes.fa; : > juncoes.tsv
for l in $LOCI; do
  read -r src ctg s e < <(awk -F'\t' -v l=$l '$3==l{print $1, $2, $4, $5}' $W/02_tabelas/mito_loci.tsv)
  F=$P/45_yahs_noec_C/contigs.fa; [ $src = hap ] && F=$P/38_purge_sat_grade/C_hc62_nhap6_s040/hap.fa
  L=$(awk -v c=$ctg '$1==c{print $2}' <($ST faidx $F -o /dev/null $ctg; seqkit grep -p $ctg $F | seqkit fx2tab -n -i -l))
  a=$((s > 15000 ? s - 15000 : 0)); b=$((e + 15000 < L ? e + 15000 : L))
  { echo ">$l"; $ST faidx $F $ctg:$((a+1))-$b | tail -n +2; } >> regioes.fa
  printf "%s\t%d\t%d\t%d\n" $l $((s-a)) $((e-a)) $((b-a)) >> juncoes.tsv
done
$MM -c -x map-ont -t $T -K 10M -f 200 -N 20 regioes.fa $W/03_reads/recrutados.fa 2> juncoes.mm.log > juncoes.paf
python3 -I -B - <<'PY' | tee juncoes_apoio.tsv
J = {l.split()[0]: tuple(map(int, l.split()[1:])) for l in open("juncoes.tsv")}
spans = {}
for line in open("juncoes.paf"):
    f = line.rstrip("\n").split("\t")
    de = next(float(x[5:]) for x in f[12:] if x.startswith("de:f:"))
    spans.setdefault(f[5], []).append((int(f[7]), int(f[8]), de, f[0]))
print("locus\tjuncao\tpos_na_regiao\treads_atravessam_de<=0.02\treads_atravessam_de<=0.01\treads_atravessam_qualquer_de")
for l, (s, e, L) in J.items():
    for nome, p in (("esquerda", s), ("direita", e)):
        if p < 1000 or p > L - 1000:
            print(l, nome, p, "ponta do contig", "-", "-", sep="\t")
            continue
        h = [x for x in spans.get(l, []) if x[0] <= p - 1000 and x[1] >= p + 1000]
        print(l, nome, p, len({x[3] for x in h if x[2] <= 0.02}), len({x[3] for x in h if x[2] <= 0.01}), len({x[3] for x in h}), sep="\t")
PY
echo "49 juncoes ok"
