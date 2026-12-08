#!/usr/bin/env bash
# EGAPx v1.0.1 — iniciado em 01/12/2026 por ordem do usuário
set -euo pipefail
source ~/bin/egapx/venv/bin/activate
cd /home/thiagomafra/projetos/asf/seminigra/80_anotacao/egapx
python egapx_v1.0.1/ui/egapx.py Mmer_egapx.yaml -e singularity -c egapx_config_v101 \
  -w work -o out_run -lc local_cache -dv egapxsupportdata_20260709
