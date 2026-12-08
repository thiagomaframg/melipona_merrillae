#!/bin/bash
# Uso: bash scripts/49_com_guard.sh scripts/49_mito_cr_analise.sh
exec ~/bin/anaconda3/envs/medaka/bin/python -I -B ~/projetos/asf/seminigra/scripts/49_mito_cr_analise.py ~/projetos/asf/seminigra/49_mitocondria/11_regiao_controle/borda.fq 12
