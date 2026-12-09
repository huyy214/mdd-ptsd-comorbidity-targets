#!/usr/bin/env bash
# lim_prod.sh - 50 ns production run of (+)-limonene @ SLC12A5 (same protocol as delta-cadinene).
# Restarts from md.cpt if one exists: after any interruption simply run the script again.
#
# Launch DETACHED (a plain nohup job dies together with the WSL session that started it):
#   cd ~/md_run_lim && setsid nohup bash lim_prod.sh > prod_nohup.log 2>&1 < /dev/null &
#
# Progress (the only reliable number; file sizes on /mnt/f lag):
#   grep -c "Finished mdrun" md.log ; gmx check -f md.xtc | grep "Last frame"
# Every event is appended to run_status.txt.
set -u
export PATH="$HOME/miniconda3/envs/md/bin:$PATH"
cd "$HOME/md_run_lim"
MD_DATA="${MD_DATA:-$HOME/md_data}"   # root folder holding 01_delta-cadinene/ and 02_limonene/
DST="$MD_DATA/02_limonene"
note() { echo "[$(date '+%F %T')] $*" | tee -a run_status.txt; }

if ! grep -q "Finished mdrun" md.log 2>/dev/null; then
  [ -f md.tpr ] || gmx grompp -f md.mdp -c npt.gro -r npt.gro -t npt.cpt -p topol.top -o md.tpr -maxwarn 10
  if [ -f md.cpt ]; then
    note "production restart from checkpoint (pid $$)"
    gmx mdrun -deffnm md -nb gpu -pme gpu -bonded gpu -update gpu -cpi md.cpt -cpt 5 \
      || { note "mdrun stopped with an error (exit $?) - run lim_prod.sh again to continue"; exit 1; }
  else
    note "production start (pid $$)"
    gmx mdrun -deffnm md -nb gpu -pme gpu -bonded gpu -update gpu -cpt 5 \
      || { note "mdrun stopped with an error (exit $?) - run lim_prod.sh again to continue"; exit 1; }
  fi
fi

if grep -q "Finished mdrun" md.log; then
  note "production finished: $(grep 'Performance' md.log | tail -1 | awk '{print $(NF-3)" ns/day"}')"
  # Copy the complete run back to the data folder.  The WSL copy is never deleted here; every file is
  # byte-compared after copying, and nothing is copied if the external drive is not reachable.
  if touch "$DST/.write_test" 2>/dev/null; then
    rm -f "$DST/.write_test"
    note "copying results to $DST"
    ok=1
    for f in em.gro nvt.gro npt.gro md.gro md.cpt md_prev.cpt md.edr md.log md.tpr md.xtc em.log nvt.log npt.log \
             em.tpr nvt.tpr npt.tpr em.mdp nvt.mdp npt.mdp md.mdp topol.top system.gro lim_stage.sh lim_prod.sh \
             topol_Protein_chain_A.itp topol_Protein_chain_A2.itp topol_Protein_chain_A3.itp \
             posre_Protein_chain_A.itp posre_Protein_chain_A2.itp posre_Protein_chain_A3.itp \
             lig_limonene.acpype/lig_limonene_GMX.itp; do
      [ -f "$f" ] || continue
      [ -f "$DST/$f" ] || cp "$f" "$DST/$f"
      if cmp -s "$f" "$DST/$f"; then :; else cp "$f" "$DST/$f"; cmp -s "$f" "$DST/$f" || { ok=0; echo "  copy NOT verified: $f" >> run_status.txt; }; fi
    done
    [ $ok = 1 ] && note "results copied to $DST - all files byte-verified" \
                || note "copy INCOMPLETE (see lines above) - WSL copy kept in ~/md_run_lim"
  else
    note "data folder not reachable - results kept in ~/md_run_lim (copy manually)"
  fi
else
  note "production ended without 'Finished mdrun' (interrupted) - run lim_prod.sh again to continue"
fi
