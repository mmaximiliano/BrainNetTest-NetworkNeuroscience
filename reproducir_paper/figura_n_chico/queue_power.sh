#!/bin/bash
# queue_power.sh <wait_file> <jobs...>  each job "ex:n:level"
W=$1; shift
while [ ! -f "$W" ]; do sleep 15; done
for j in "$@"; do IFS=: read ex n lev <<< "$j"; N_SIMS=200 Rscript run_power.R $ex $n $lev > logs/power_${ex}_n${n}_${lev}.log 2>&1; done
touch logs/DONE_$(echo "$1" | cut -d: -f1)_queue
