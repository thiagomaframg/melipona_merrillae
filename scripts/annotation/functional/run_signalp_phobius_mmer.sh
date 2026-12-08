#!/usr/bin/env bash
set -euo pipefail
# InterProScan 6 só com SignalP-Euk (e Phobius, quando houver) - Melipona merrillae
# Uso: APPS="signalp_euk" bash run_signalp_phobius_mmer.sh    (ou APPS="signalp_euk,phobius")
APPS="${APPS:-signalp_euk}"
BASE=/home/thiagomafra/projetos/asf/seminigra/80_anotacao
RUNDIR="${BASE}/funcional/interproscan6_signalp_phobius"
PROTEINS="${BASE}/avaliacao/isoforma_longa/Mmer_proteins_longest.faa"
DATADIR="/home/thiagomafra/projetos/interproscan6_test/data"
OUTDIR="${RUNDIR}/out_${APPS//,/_}"
WORKDIR="${RUNDIR}/work_${APPS//,/_}"
APPTAINER_CACHE="${BASE}/funcional/interproscan6/apptainer_cache"
NF_CONFIG="${RUNDIR}/nextflow.config"
LICENSED_CONFIG="${RUNDIR}/licensed_apps.conf"
SIGNALP_DIR="${BASE}/funcional/licensed_apps/signalp6_fast_patched"
PHOBIUS_DIR="${PHOBIUS_DIR:-${BASE}/funcional/licensed_apps/phobius/1.01}"

mkdir -p "${RUNDIR}" "${OUTDIR}" "${WORKDIR}"
cd "${RUNDIR}"
export NXF_APPTAINER_CACHEDIR="${APPTAINER_CACHE}" NXF_OFFLINE=true
export JAVA_TOOL_OPTIONS="-Duser.language=en -Duser.country=US" LC_ALL=C

[[ -s "${SIGNALP_DIR}/signalp-6-package/models/distilled_model_signalp6.pt" ]] || { echo "ERRO: SignalP6 corrigido ausente"; exit 1; }
if [[ "${APPS}" == *phobius* && ! -s "${PHOBIUS_DIR}/phobius.pl" ]]; then echo "ERRO: ${PHOBIUS_DIR}/phobius.pl ausente"; exit 1; fi

cat > "${NF_CONFIG}" <<EOT
process {
    executor = 'local'
    cpus = 32
    memory = '100.GB'
    beforeScript = '''
        export PATH=/usr/local/bin:/usr/bin:/bin:/home/thiagomafra/bin/ips_python_shim:\$PATH
    '''
}
executor { queueSize = 20 }
apptainer {
    enabled = true
    autoMounts = true
    cacheDir = '${APPTAINER_CACHE}'
    runOptions = '--bind /home/thiagomafra:/home/thiagomafra --bind /data:/data --bind /opt/apps:/opt/apps'
}
EOT

cat > "${LICENSED_CONFIG}" <<EOT
params {
    appsConfig {
        signalp_euk {
            name = "SignalP-Euk"
            organism = "eukarya"
            dir = "${SIGNALP_DIR}"
            mode = "fast"
            has_data = false
            use_gpu = false
        }
        phobius {
            name = "Phobius"
            dir = "${PHOBIUS_DIR}"
            has_data = false
        }
    }
}
EOT

nextflow run ebi-pf-team/interproscan6 -r 6.0.0 -profile apptainer \
    -c "${NF_CONFIG}" -c "${LICENSED_CONFIG}" -work-dir "${WORKDIR}" -resume \
    --input "${PROTEINS}" --outdir "${OUTDIR}" --datadir "${DATADIR}" \
    --formats TSV,XML,GFF3,JSON --applications "${APPS}" --interpro 109.0 \
    --goterms --pathways --no-matches-api
echo "FIM: $(date)"
