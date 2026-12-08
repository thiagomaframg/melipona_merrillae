#!/usr/bin/env bash
# Contagem de k-mers (KMC) nas reads Hi-C trimadas -> histogramas. Modelagem em 04_genomescope.sh
set -euo pipefail
P=$HOME/projetos/asf/seminigra; cd $P/04_tamanho_genoma
ls $P/02_trim/hic/*_1.trim.fq.gz $P/02_trim/hic/*_2.trim.fq.gz > hic_files.txt
for K in 21 31; do
  mkdir -p k$K/tmp
  kmc -k$K -m48 -t16 -ci1 -cs65535 -fq @hic_files.txt k$K/hic k$K/tmp
  kmc_tools transform k$K/hic histogram k$K/hic_k$K.hist -cx100000
  rm -rf k$K/tmp k$K/hic.kmc_pre k$K/hic.kmc_suf
done
