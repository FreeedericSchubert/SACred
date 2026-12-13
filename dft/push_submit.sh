#!/bin/bash
# Push run directories and the cluster scripts to Curta (~/sac_dft) and submit exactly those directories there
# (submit.sh: one job array per set of identical resources, one task per directory; no excluded nodes). Needs the FU network or VPN. Files already on Curta
# are kept (relax.in may hold a restart geometry), except the control files resources, scf_conv_thr and scf_tot_mag: they are
# written only here (dft/make_inputs.py), so a changed one replaces the old copy (e.g. more memory for a rerun).
#   bash dft/push_submit.sh -n $(cat dft/blocks_1_3.txt)    # push, then only list what would be submitted
#   bash dft/push_submit.sh $(cat dft/blocks_1_3.txt)       # push and submit
set -e
cd "$(dirname "$0")"
dry=""
[ "$1" = -n ] && { dry=-n; shift; }
tar -C curta -cf - step.py submit.sh | ssh curta "mkdir -p sac_dft && tar -C sac_dft -xf -"
tar -cf - --exclude='*.out' --exclude='*.out.*' "$@" | ssh curta "tar -C sac_dft --skip-old-files -xf -"
find "$@" \( -name resources -o -name scf_conv_thr -o -name scf_tot_mag \) -print0 | tar -cf - --null -T - | ssh curta "tar -C sac_dft -xf -"
ssh curta "cd sac_dft && bash submit.sh $dry $*"
