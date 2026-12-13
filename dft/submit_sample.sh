#!/bin/bash
# Push the run directories of the random DFT sample (data/xtb_selected_sample.csv, Q5 of paper/open_questions.py)
# to Curta (~/sac_dft) and submit them there with submit.sh (one job per structure: 16 cores, 20 GB, 6 h).
# Only these directories: older unfinished runs on Curta are left alone. Needs the FU network or VPN.
# Run again, it submits only the runs that are neither finished nor queued; they continue from their last geometry
# (new files such as scf_conv_thr or resources are pushed, files already on Curta are kept). A run still unfinished
# after three 6 h jobs counts as missing for its site and is not submitted again (paper/open_questions.md, Q5).
#   bash dft/submit_sample.sh -n    # push, then only list what would be submitted
#   bash dft/submit_sample.sh       # push and submit
set -e
cd "$(dirname "$0")"
dirs=$(tail -n +2 ../data/xtb_selected_sample.csv | cut -d, -f1 | tr ':' '_' | tr -d '=' | sed 's|^|runs/graphene/|' | tr '\n' ' ')
for d in $dirs; do
    ls "$d"/*/relax.in > /dev/null 2>&1 || { echo "$d has no inputs: python dft/make_inputs.py sample"; exit 1; }
done
tar -cf - --exclude='*.out' --exclude='*.out.*' $dirs | ssh curta "tar -C sac_dft --skip-old-files -xf -"
ssh curta "cd sac_dft && bash submit.sh $1 $dirs"
