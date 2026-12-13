# projwfc.x PDOS on the 3x3x1 SCF in relax.in (dft/pdos_inputs.py all)
nk=1; grep -q "nspin = 2" relax.in && nk=2
mpirun projwfc.x -nk $nk -in projwfc.in > projwfc.out
grep -q "JOB DONE" projwfc.out || exit 1
tar czf pdos_scf.tgz pdos.pdos_* && rm -f pdos.pdos_*
gzip -f projwfc.out
[ -f pdos_scf.tgz ]
