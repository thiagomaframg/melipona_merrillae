#!/usr/bin/env bash
set -euo pipefail
cd /home/thiagomafra/projetos/asf/seminigra/80_anotacao/egapx/singularity_cache
export APPTAINER_CACHEDIR=$PWD/apptainer_cache APPTAINER_TMPDIR=$PWD/apptainer_tmp
apptainer pull ncbi-egapx-1.0.1.img docker://ncbi/egapx:1.0.1
