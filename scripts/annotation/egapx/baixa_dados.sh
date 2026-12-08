#!/usr/bin/env bash
set -euo pipefail
source ~/bin/egapx/venv/bin/activate
cd /home/thiagomafra/projetos/asf/seminigra/80_anotacao/egapx
python ~/bin/egapx/ui/egapx.py Mmer_egapx.yaml -dn -dv egapxsupportdata_20260709 \
  -lc local_cache -e singularity -c egapx_config -w work -o out
