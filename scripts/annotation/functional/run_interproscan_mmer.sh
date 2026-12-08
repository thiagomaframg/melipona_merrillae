#!/usr/bin/env bash
set -euo pipefail

# ============================================================
# InterProScan 6 - EGAPx Melipona merrillae
# Input: proteínas EGAPx, longest isoform per gene
# Execução: Nextflow + Apptainer (sem SignalP/Phobius: licenciados não disponíveis)
# ============================================================

SPECIES="Mmer"

RUNDIR="/home/thiagomafra/projetos/asf/seminigra/80_anotacao/funcional/interproscan6"

PROTEINS="/home/thiagomafra/projetos/asf/seminigra/80_anotacao/avaliacao/isoforma_longa/Mmer_proteins_longest.faa"

DATADIR="/home/thiagomafra/projetos/interproscan6_test/data"

OUTDIR="${RUNDIR}/interproscan6/${SPECIES}_go_pathways_out"
WORKDIR="${RUNDIR}/interproscan6/${SPECIES}_go_pathways_work"

IPS_VERSION="6.0.0"
PROFILE="apptainer"

MAX_CPUS=32
MAX_MEMORY="100.GB"
QUEUE_SIZE=20

LICENSED_CONFIG="${RUNDIR}/licensed_interproscan6_signalp_phobius.conf"
NF_CONFIG="${RUNDIR}/nextflow.config"

APPTAINER_CACHE="${RUNDIR}/apptainer_cache"

mkdir -p "${RUNDIR}" "${OUTDIR}" "${WORKDIR}" "${APPTAINER_CACHE}"
cd "${RUNDIR}"

export NXF_APPTAINER_CACHEDIR="${APPTAINER_CACHE}"
export JAVA_TOOL_OPTIONS="-Duser.language=en -Duser.country=US"
export LC_ALL=C

echo "============================================================"
echo "InterProScan 6 - ${SPECIES}"
echo "Data: $(date)"
echo "Host: $(hostname)"
echo "Usuário: $(whoami)"
echo "============================================================"
echo
echo "Proteínas:        ${PROTEINS}"
echo "Datadir:          ${DATADIR}"
echo "Outdir:           ${OUTDIR}"
echo "Workdir:          ${WORKDIR}"
echo "Nextflow config:  ${NF_CONFIG}"
echo "Licensed config:  ${LICENSED_CONFIG}"
echo "Apptainer cache:  ${NXF_APPTAINER_CACHEDIR}"
echo

# ------------------------
# Checagens básicas
# ------------------------

if [[ ! -s "${PROTEINS}" ]]; then
    echo "ERRO: arquivo de proteínas não encontrado ou vazio:"
    echo "${PROTEINS}"
    exit 1
fi

if [[ ! -d "${DATADIR}" ]]; then
    echo "ERRO: diretório de bancos do InterProScan não encontrado:"
    echo "${DATADIR}"
    exit 1
fi

if ! command -v nextflow >/dev/null 2>&1; then
    echo "ERRO: nextflow não encontrado no PATH."
    exit 1
fi

if ! command -v apptainer >/dev/null 2>&1; then
    echo "ERRO: apptainer não encontrado no PATH."
    exit 1
fi

echo "Nextflow usado:"
which nextflow
nextflow -version
echo

echo "Apptainer:"
apptainer --version
echo

echo "Número de sequências proteicas:"
grep -c "^>" "${PROTEINS}"
echo

echo "Primeiros cabeçalhos:"
awk '/^>/ {print; n++} n==10 {exit}' "${PROTEINS}"
echo

# ------------------------
# Config local do Nextflow
# ------------------------

cat > "${NF_CONFIG}" <<EOF
process {
    executor = 'local'

    cpus = ${MAX_CPUS}
    memory = '${MAX_MEMORY}'

    beforeScript = '''
        export PATH=/usr/local/bin:/usr/bin:/bin:/home/thiagomafra/bin/ips_python_shim:\$PATH
    '''
}

executor {
    queueSize = ${QUEUE_SIZE}
}

apptainer {
    enabled = true
    autoMounts = true
    cacheDir = '${APPTAINER_CACHE}'
    runOptions = '--bind /home/thiagomafra:/home/thiagomafra --bind /data:/data --bind /opt/apps:/opt/apps'
}
EOF

# ------------------------
# Execução
# ------------------------

echo "Iniciando InterProScan 6 completo..."
echo

nextflow run ebi-pf-team/interproscan6 \
    -r "${IPS_VERSION}" \
    -profile "${PROFILE}" \
    -c "${NF_CONFIG}" \
    -work-dir "${WORKDIR}" \
    -resume \
    --input "${PROTEINS}" \
    --outdir "${OUTDIR}" \
    --datadir "${DATADIR}" \
    --formats TSV,XML,GFF3,JSON \
    --applications CDD,Gene3D,MobiDB-lite,NCBIfam,PANTHER,Pfam,PIRSF,PIRSR,PRINTS,SFLD,SMART,SUPERFAMILY \
    --interpro 109.0 \
    --goterms \
    --pathways \
    --no-matches-api

echo
echo "============================================================"
echo "InterProScan finalizado"
echo "Resultados em:"
echo "${OUTDIR}"
echo "============================================================"
echo

echo "Arquivos gerados:"
ls -lh "${OUTDIR}" || true
echo

echo "Resumo dos arquivos TSV:"
if ls "${OUTDIR}"/*.tsv >/dev/null 2>&1; then
    wc -l "${OUTDIR}"/*.tsv
else
    echo "Nenhum TSV encontrado."
fi

echo
echo "Proteínas com pelo menos uma anotação no TSV:"
if ls "${OUTDIR}"/*.tsv >/dev/null 2>&1; then
    TSV=$(ls "${OUTDIR}"/*.tsv | head -n 1)
    cut -f1 "${TSV}" | sort -u | wc -l
fi

echo
echo "Entradas SignalP no TSV:"
if ls "${OUTDIR}"/*.tsv >/dev/null 2>&1; then
    TSV=$(ls "${OUTDIR}"/*.tsv | head -n 1)
    grep -i "SignalP" "${TSV}" | wc -l || true
fi

echo
echo "Entradas Phobius no TSV:"
if ls "${OUTDIR}"/*.tsv >/dev/null 2>&1; then
    TSV=$(ls "${OUTDIR}"/*.tsv | head -n 1)
    grep -i "Phobius" "${TSV}" | wc -l || true
fi

echo
echo "Fim: $(date)"
