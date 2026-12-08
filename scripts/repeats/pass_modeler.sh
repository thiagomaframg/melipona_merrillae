#!/bin/bash
set -euo pipefail
W=~/projetos/asf/seminigra/44_repeats_anotacao/modeler; cd $W
ln -sf ../pass1_v0/Mmer.fasta.masked Mmer.satellite_hardmasked.fasta
/opt/apps/RepeatModeler-2.0.3/BuildDatabase -name Mmer_RMdb -engine ncbi Mmer.satellite_hardmasked.fasta > 02a_BuildDatabase.log 2>&1
/opt/apps/RepeatModeler-2.0.3/RepeatModeler -database Mmer_RMdb -engine ncbi -pa 8 -LTRStruct -srand 1795563371 > 02b_RepeatModeler.log 2>&1
echo "$(date) ok" > modeler.done
