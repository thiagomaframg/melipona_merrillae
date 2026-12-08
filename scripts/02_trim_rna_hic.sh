#!/usr/bin/env bash
# Trimagem com fastp a partir dos reads RAW (rawdata do fornecedor).
# Instrumento NovaSeq X (2 cores) -> --trim_poly_g. Reads PE150.
set -euo pipefail
P=$HOME/projetos/asf/seminigra
cd $P

# RNA-seq (anotação): remoção de adaptadores (detecção PE), poly-G, corte de cauda por janela, min 50 nt
for s in 002T0001 002T0002 002T0003; do
  fastp -i 00_dados/rna/${s}_1.raw.fq.gz -I 00_dados/rna/${s}_2.raw.fq.gz \
        -o 02_trim/rna/${s}_1.trim.fq.gz -O 02_trim/rna/${s}_2.trim.fq.gz \
        --detect_adapter_for_pe --trim_poly_g \
        --cut_right --cut_right_window_size 4 --cut_right_mean_quality 20 \
        --length_required 50 --thread 8 \
        --html 02_trim/rna/${s}.fastp.html --json 02_trim/rna/${s}.fastp.json \
        --report_title "RNA ${s}" > logs/fastp_rna_${s}.log 2>&1 &
done

# Hi-C: trimagem conservadora (sem corte de início; pares preservados), min 50 nt
fastp -i 00_dados/hic/003H0001_1.raw.fq.gz -I 00_dados/hic/003H0001_2.raw.fq.gz \
      -o 02_trim/hic/003H0001_1.trim.fq.gz -O 02_trim/hic/003H0001_2.trim.fq.gz \
      --detect_adapter_for_pe --trim_poly_g \
      --cut_tail --cut_tail_window_size 4 --cut_tail_mean_quality 15 \
      --length_required 50 --thread 16 \
      --html 02_trim/hic/003H0001.fastp.html --json 02_trim/hic/003H0001.fastp.json \
      --report_title "HiC 003H0001" > logs/fastp_hic_003H0001.log 2>&1 &
wait
