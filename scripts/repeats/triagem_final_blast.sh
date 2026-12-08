#!/bin/bash
# Entradas da triagem da biblioteca final do RepeatModeler (satélites + origem mitocondrial).
# Saídas em 44_repeats_anotacao/triagem_final. Reaproveita triagem/maskdb (genoma com MmerSat01/02 em N).
set -euo pipefail
P=~/projetos/asf/seminigra; W=$P/44_repeats_anotacao
mkdir -p $W/triagem_final; cd $W/triagem_final
RMLIB=$W/modeler/Mmer_RMdb-families.fa
MITO=$P/49_mitocondria/10_final/Mmer_mitogenoma_v4.fasta
MSCUT=~/projetos/asf/capixaba/montagem/mitogenoma/Mscutellaris_mtDNA.fasta

# consensos só com o ID da família; classe do RepeatClassifier à parte
awk '/^>/{split(substr($1,2),a,"#"); print ">" a[1]; print a[1] "\t" a[2] > "classes.tsv"; next}{print}' $RMLIB > consensi.fa
trf consensi.fa 2 7 7 80 10 50 2000 -h -ngs > consensi.trf.ngs || true
test -s consensi.trf.ngs

F="6 qseqid sseqid pident length qstart qend sstart send evalue bitscore qlen"
blastn -task blastn -query consensi.fa -subject $W/lib/MmerSats_v1.fa -evalue 1e-5 -outfmt "$F" > fam_vs_sats.tsv
blastn -task blastn -db $W/triagem/maskdb -query consensi.fa -evalue 1e-10 -perc_identity 65 \
    -max_target_seqs 100000 -num_threads 32 -mt_mode 1 -outfmt "$F" > fam_vs_genome.tsv

# referências mitocondriais e controle negativo (sequências invertidas, sem complementar)
python3 -I - "$MITO" "$MSCUT" <<'PY'
import sys
recs = []
for path in sys.argv[1:]:
    for block in open(path).read().split('>')[1:]:
        head, *lines = block.split('\n')
        recs.append((head.split()[0], ''.join(lines)))
with open('mito_ref.fa', 'w') as a, open('mito_ref_rev.fa', 'w') as b:
    for n, s in recs:
        a.write(f'>{n}\n{s}\n')
        b.write(f'>{n}_rev\n{s[::-1]}\n')
PY
makeblastdb -in $P/41_hic_yahs_C/contigs.fa -dbtype nucl -out contigsdb > makeblastdb.log
for R in "" _rev; do
    blastn -task blastn -query consensi.fa -subject mito_ref$R.fa -evalue 1e-5 -outfmt "$F" > fam_vs_mito$R.tsv
    blastn -task blastn -query mito_ref$R.fa -db contigsdb -evalue 1e-5 -perc_identity 80 \
        -max_target_seqs 100000 -max_hsps 1000000 -num_threads 8 -outfmt "$F" > mito_vs_genome$R.tsv
done
echo "$(date) ok" > blast.done
