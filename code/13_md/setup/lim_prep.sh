#!/bin/bash
# lim_prep.sh - stage the (+)-limonene inputs on WSL-native storage.
# The external F drive must not carry a long-running job (it drops when bumped), so the run
# directory is ~/md_run_lim; results are copied back to F: when the run has finished.
# usage (WSL): bash lim_prep.sh
set -e
MD_DATA="${MD_DATA:-$HOME/md_data}"   # root folder holding 01_delta-cadinene/ and 02_limonene/
SRC2="$MD_DATA/02_limonene"
SRC1="$MD_DATA/01_delta-cadinene"
W=$HOME/md_run_lim
mkdir -p "$W"; cd "$W"
# topology + coordinates + C-alpha-only position restraints of the limonene system
cp "$SRC2"/system.gro "$SRC2"/topol.top "$SRC2"/topol_Protein_chain_A*.itp "$SRC2"/posre_Protein_chain_A*.itp .
mkdir -p lig_limonene.acpype
cp "$SRC2"/lig_limonene.acpype/lig_limonene_GMX.itp lig_limonene.acpype/
# the four parameter files are shared with the delta-cadinene system (identical protocol)
cp "$SRC1"/em.mdp "$SRC1"/nvt.mdp "$SRC1"/npt.mdp "$SRC1"/md.mdp .
echo "=== staged in $W ==="
ls -la . lig_limonene.acpype | awk '{print $5, $9}'
echo "--- atoms: system.gro / topology ---"
sed -n '2p' system.gro
awk '/^\[ molecules \]/{f=1} f && NF==2 && $1!~/;/ {print "  ", $1, $2}' topol.top
grep -c "^\s*[0-9]" lig_limonene.acpype/lig_limonene_GMX.itp >/dev/null && echo "ligand itp OK ($(grep -ci 'atomtype\|\[ atoms \]' lig_limonene.acpype/lig_limonene_GMX.itp) sections)"
grep -n "POSRES\|posre" topol_Protein_chain_A.itp topol_Protein_chain_A2.itp topol_Protein_chain_A3.itp | head -6
echo "--- restraint atoms per segment (CA only) ---"
for f in posre_Protein_chain_A.itp posre_Protein_chain_A2.itp posre_Protein_chain_A3.itp; do
  echo "  $f: $(awk '/^\[ position_restraints \]/{f=1;next} /^\[/{f=0} f && NF>=5' "$f" | wc -l) atoms"
done
