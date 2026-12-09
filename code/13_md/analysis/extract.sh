#!/bin/bash
# extract.sh - pull protein + ligand (PBC-corrected) trajectories and key frames
#              from the 50 ns production run of one MD system.
# usage (WSL):  bash extract.sh [system_dir_on_/mnt/f]
#   default system dir = MD data/01_delta-cadinene
# Work dir is WSL-native storage (~/md_fig): the external F drive must not be
# written by long-running jobs.  Outputs are copied back by the caller.
# NOTE: group selection numbers are 0-based in this GROMACS build (2026.3) and
#       quoted group names are NOT accepted on stdin; numbers are used instead.
set -e
export PATH=$HOME/miniconda3/envs/md/bin:$PATH
SRC="${1:-${MD_DATA:-$HOME/md_data}/01_delta-cadinene}"
W=$HOME/md_fig
mkdir -p "$W"; cd "$W"
[ -f md.xtc ] || cp "$SRC/md.xtc" "$SRC/md.tpr" .
rm -f prot_compact.trr lig_compact.trr prot_whole.trr lig_whole.trr final_*.pdb t0_*.pdb

printf 'r UNL\nq\n' | gmx make_ndx -f md.tpr -o idx.ndx >/dev/null 2>&1
grpno() { grep '^\[' idx.ndx | grep -n "$1" | head -1 | cut -d: -f1; }   # 1-based
CA=$(( $(grpno 'C-alpha') - 1 )); PROT=$(( $(grpno '\[ Protein *\]') - 1 )); UNL=$(( $(grpno 'UNL') - 1 ))
echo "groups (0-based): C-alpha=$CA Protein=$PROT UNL=$UNL"

sel() { grep -E 'Selected|Error|error|Fatal' || true; }
# compact: protein centred, every molecule in the periodic image nearest the centre
printf "$CA\n$PROT\n" | gmx trjconv -f md.xtc -s md.tpr -n idx.ndx -o prot_compact.trr -pbc mol -ur compact -center 2>&1 | sel
printf "$CA\n$UNL\n"  | gmx trjconv -f md.xtc -s md.tpr -n idx.ndx -o lig_compact.trr  -pbc mol -ur compact -center 2>&1 | sel
# whole: molecules made whole, periodic images left as stored in md.xtc
printf "$PROT\n" | gmx trjconv -f md.xtc -s md.tpr -n idx.ndx -o prot_whole.trr -pbc whole 2>&1 | sel
printf "$UNL\n"  | gmx trjconv -f md.xtc -s md.tpr -n idx.ndx -o lig_whole.trr  -pbc whole 2>&1 | sel
# key frames (compact)
printf "$CA\n$PROT\n" | gmx trjconv -f md.xtc -s md.tpr -n idx.ndx -o final_prot.pdb -pbc mol -ur compact -center -dump 50000 2>&1 | sel
printf "$CA\n$UNL\n"  | gmx trjconv -f md.xtc -s md.tpr -n idx.ndx -o final_lig.pdb  -pbc mol -ur compact -center -dump 50000 2>&1 | sel
printf "$CA\n$UNL\n"  | gmx trjconv -f md.xtc -s md.tpr -n idx.ndx -o t0_lig.pdb      -pbc mol -ur compact -center -dump 0 2>&1 | sel
ls -la *.trr *.pdb | awk '{print $5, $9}'
