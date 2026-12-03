#!/bin/bash
# extra null simulations (300 per n = 20, 50 and example), independent seeds
W=$1; shift
while [ ! -f "$W" ]; do sleep 15; done
for j in "$@"; do IFS=: read ex n lev <<< "$j"; SEED_OFFSET=50000 OUT_SUFFIX=_b N_SIMS=300 Rscript run_power.R $ex $n $lev > logs/power_${ex}_n${n}_${lev}_b.log 2>&1; done
