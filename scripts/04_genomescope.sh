#!/usr/bin/env bash
# GenomeScope2 (container do pipeasm) sobre os histogramas KMC, testando ploidias 1 (macho haploide), 2 (diploide) e 3-4 (pool de indivíduos).
set -uo pipefail
P=$HOME/projetos/asf/seminigra; cd $P/04_tamanho_genoma
SIF=$P/pipeasm_run1/pipeasm/sif_dir/genomescope.sif
for K in ${@:-21 31}; do
  for PL in 1 2 3 4; do
    singularity exec $SIF Rscript /genomescope2/genomescope.R -i k$K/hic_k$K.hist -k $K -p $PL -o k$K/gs2_p$PL -n hic_k${K}_p$PL > k$K/gs2_p$PL.log 2>&1 \
      || echo "k=$K p=$PL FALHOU"
  done
done
