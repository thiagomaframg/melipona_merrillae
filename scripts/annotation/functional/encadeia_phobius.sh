#!/usr/bin/env bash
# espera o SignalP (PID 3749079) terminar e então roda o Phobius no mesmo pipeline
while kill -0 3749079 2>/dev/null; do sleep 20; done
cd /home/thiagomafra/projetos/asf/seminigra
PHOBIUS_DIR=/opt/apps/interproscan-5.70-102.0/bin/phobius/1.01 APPS=phobius setsid bash 80_anotacao/funcional/run_signalp_phobius_mmer.sh > 80_anotacao/logs/phobius.log 2>&1 < /dev/null &
sleep 5
P=$(ps -eo pid,args | awk '$2=="bash" && $3 ~ /run_signalp_phobius_mmer/ {print $1; exit}')
echo "$P" > 80_anotacao/logs/phobius.pid
setsid bash scripts/guard_mem.sh "$P" 30 > 80_anotacao/logs/phobius_guard.log 2>&1 < /dev/null &
while kill -0 "$P" 2>/dev/null; do sleep 20; done
echo "PHOBIUS_TERMINOU"
