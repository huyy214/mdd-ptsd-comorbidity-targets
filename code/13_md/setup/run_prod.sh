#!/usr/bin/env bash
# 50 ns production run for delta-cadinene @ SLC12A5
# usage (from WSL):  bash run_prod.sh [nsteps]
#   default nsteps = 25,000,000 (50 ns @ 2 fs)
set -eu

export PATH="$HOME/miniconda3/envs/md/bin:$HOME/miniconda3/bin:$PATH"
MD_DATA="${MD_DATA:-$HOME/md_data}"   # root folder holding 01_delta-cadinene/ and 02_limonene/
DIR="$MD_DATA/01_delta-cadinene"
cd "$DIR"

STEPS="${1:-25000000}"
MDP="_prod.mdp"
sed "s/^nsteps.*/nsteps          = ${STEPS}/" md.mdp > "$MDP"

echo "[$(date '+%F %T')] grompp ..."
gmx grompp -f "$MDP" -c npt.gro -r npt.gro -t npt.cpt -p topol.top -o md.tpr -maxwarn 10

echo "[$(date '+%F %T')] mdrun ${STEPS} steps ..."
gmx mdrun -deffnm md -nb gpu -pme gpu -bonded gpu -update gpu -cpi md.cpt

echo "[$(date '+%F %T')] done"
grep -E "Performance" md.log || true
