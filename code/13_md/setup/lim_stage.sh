#!/bin/bash
# lim_stage.sh <em|nvt|npt> - one equilibration stage of the (+)-limonene @ SLC12A5 system,
# run in the foreground so that it can be checked before the next stage starts.
# Protocol identical to the delta-cadinene system (same mdp files, same commands).
set -e
export PATH="$HOME/miniconda3/envs/md/bin:$PATH"
cd "$HOME/md_run_lim"
case "$1" in
  em)
    gmx grompp -f em.mdp -c system.gro -r system.gro -p topol.top -o em.tpr -maxwarn 10
    # steep integrator: PME and bonded cannot run on the GPU during EM
    gmx mdrun -deffnm em -nb gpu -pme cpu -bonded cpu
    echo "--- EM summary ---"
    grep -E "Steepest Descents|Potential Energy|Maximum force|Fmax" em.log | tail -4 ;;
  nvt)
    gmx grompp -f nvt.mdp -c em.gro -r em.gro -p topol.top -o nvt.tpr -maxwarn 10
    gmx mdrun -deffnm nvt -nb gpu -pme gpu -bonded gpu ;;
  npt)
    gmx grompp -f npt.mdp -c nvt.gro -r nvt.gro -t nvt.cpt -p topol.top -o npt.tpr -maxwarn 10
    gmx mdrun -deffnm npt -nb gpu -pme gpu -bonded gpu ;;
  *) echo "usage: bash lim_stage.sh em|nvt|npt"; exit 1 ;;
esac
