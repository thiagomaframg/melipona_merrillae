#!/usr/bin/env bash
# se o job foi lançado com setsid (PID = líder do grupo), mata o grupo inteiro (evita filhos órfãos)
# uso: guard_mem.sh <PID_do_script> <min_GB_disponivel>  — mata o job se MemAvailable < min por GUARD_N leituras seguidas
# (leituras a cada 15 s; default GUARD_N=3 ≈ 30 s de RAM baixa contínua, para ignorar quedas passageiras de segundos)
PID=$1; MIN=$2; N=${GUARD_N:-3}; baixo=0
while kill -0 $PID 2>/dev/null; do
  av=$(awk '/MemAvailable/{printf "%d",$2/1048576}' /proc/meminfo)
  if (( av < MIN )); then baixo=$((baixo+1)); else baixo=0; fi
  if (( baixo >= N )); then echo "$(date) MemAvailable=${av}GB < ${MIN}GB por ${baixo} leituras: encerrando PID $PID e filhos"; PG=$(ps -o pgid= -p $PID | tr -d ' '); if [ "$PG" = "$PID" ]; then kill -TERM -- -$PG; else pkill -TERM -P $PID; kill -TERM $PID; fi; exit 1; fi
  sleep 15
done
