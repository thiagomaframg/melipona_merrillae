#!/bin/bash
# Teste do arranjo alternativo do scaffold_7 (CSE em 17.568.563), numa cópia. A 69_final não é alterada.
#   alt = montado[1..17559912] + inverso_complementar(montado[17568563..17577297]) + montado[17593719..fim]
# (junções das leituras, descontadas as micro-homologias de 4 e 5 pb). Remapeia as MESMAS leituras (todas as que tinham
# algum alinhamento em scaffold_7:17.500.000-fim) contra o genoma inteiro nas duas versões, com os parâmetros do 71_.
# Uso: bash scripts/74_s7_teste.sh
set -euo pipefail
P=$HOME/projetos/asf/seminigra
W=$P/74_teste_s7
BAM=$P/71_qualidade/map/ont.bam
A=$P/69_final/curado.fa
MM=/opt/apps/minimap2/minimap2
T=${T:-32}
mkdir -p "$W"
log() { echo "$(date '+%F %T') $*"; }

if [ ! -s "$W/curado_s7alt.fa" ]; then
  log "montando a cópia com o scaffold_7 alternativo"
  python3 -I - "$A" "$W/curado_s7alt.fa.tmp" <<'EOF'
import sys
tab = str.maketrans('ACGTNacgtn', 'TGCANtgcan')
nome, buf = None, []


def grava(o):
    if nome is None:
        return
    s = ''.join(buf)
    if nome == 'scaffold_7':
        assert len(s) == 17661044
        s = s[:17559912] + s[17568562:17577297].translate(tab)[::-1] + s[17593718:]
        assert len(s) == 17559912 + 8735 + 67326
        print('scaffold_7 alternativo:', len(s), 'pb')
    o.write(f'>{nome}\n' + '\n'.join(s[i:i + 80] for i in range(0, len(s), 80)) + '\n')


with open(sys.argv[2], 'w') as o:
    for l in open(sys.argv[1]):
        if l[0] == '>':
            grava(o)
            nome, buf = l[1:].split()[0], []
        else:
            buf.append(l.strip())
    grava(o)
EOF
  mv "$W/curado_s7alt.fa.tmp" "$W/curado_s7alt.fa"
fi

if [ ! -s "$W/leituras.fq.gz" ]; then
  log "extraindo as leituras da região"
  samtools view -@ 4 "$BAM" scaffold_7:17500000-17661044 | cut -f1 | sort -u > "$W/leituras.ids"
  log "leituras: $(wc -l < "$W/leituras.ids")"
  samtools view -@ "$T" -u -F 0x900 -N "$W/leituras.ids" "$BAM" | samtools fastq -@ 4 - 2> "$W/fastq.log" |
    gzip -1 > "$W/leituras.fq.gz.tmp"
  mv "$W/leituras.fq.gz.tmp" "$W/leituras.fq.gz"
fi
log "sequências extraídas: $(($(zcat "$W/leituras.fq.gz" | wc -l) / 4)) de $(wc -l < "$W/leituras.ids")"

if [ ! -s "$W/curado_s7alt2.fa" ]; then
  log "montando a cópia com o scaffold_7 alternativo 2"
  # alt2 mantém uma cópia do Gypsy entre A e o trecho invertido, na adjacência que o próprio montado traz:
  # montado[1..17559912] + inverso_complementar(montado[17568563..17585952]) + montado[17593719..fim]
  python3 -I "$P/scripts/74_s7_alt2.py" "$A" "$W/curado_s7alt2.fa.tmp"
  mv "$W/curado_s7alt2.fa.tmp" "$W/curado_s7alt2.fa"
fi

for v in montado:"$A" alternativo:"$W/curado_s7alt.fa" alternativo2:"$W/curado_s7alt2.fa"; do
  n=${v%%:*}; ref=${v#*:}
  [ -s "$W/$n.bam.bai" ] && continue
  log "mapeando: $n"
  "$MM" -ax map-ont -t "$T" -f 0.002 --secondary=no "$ref" "$W/leituras.fq.gz" 2> "$W/minimap2_$n.log" |
    samtools sort -@ 4 -o "$W/$n.bam.tmp" -
  mv "$W/$n.bam.tmp" "$W/$n.bam"
  samtools index "$W/$n.bam"
done
log "fim"
