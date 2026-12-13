# spin density (pp.x), nscf 6x6x1 and PDOS (projwfc.x) from the SCF in relax.in (dft/pdos_inputs.py)
nk=1; grep -q "nspin = 2" relax.in && nk=2
left() {    # seconds left in this job (squeue %L: [D-]HH:MM:SS, MM:SS)
    squeue -h -j $SLURM_JOB_ID -o %L | awk -F'[-:]' '{n=NF; s=$n+60*$(n-1); if(n>2) s+=3600*$(n-2); if(n>3) s+=86400*$(n-3); print s}'
}
if ! grep -q "JOB DONE" pp.out 2>/dev/null; then
    mpirun pp.x -in pp.in > pp.out
    rm -f spin.dat && gzip -f spin.cube
fi
if [ ! -f pdos_scf.tgz ]; then      # PDOS of the 3x3x1 SCF first (180 bands): kept if the nscf fails
    sed "s/filpdos = 'pdos'/filpdos = 'scfpdos'/" projwfc.in > projwfc_scf.in
    mpirun projwfc.x -nk $nk -in projwfc_scf.in > projwfc_scf.out
    grep -q "JOB DONE" projwfc_scf.out && tar czf pdos_scf.tgz scfpdos.pdos_* && rm -f scfpdos.pdos_* && gzip -f projwfc_scf.out
fi
s=$(( $(left) - 1800 )); [ $s -gt 600 ] && sed -i "s/max_seconds = [0-9]*/max_seconds = $s/" nscf.in
mpirun pw.x -nk $nk -in nscf.in > nscf.out
grep -q "JOB DONE" nscf.out || exit 1
mpirun projwfc.x -nk $nk -in projwfc.in > projwfc.out
grep -q "JOB DONE" projwfc.out || exit 1
tar czf pdos.tgz pdos.pdos_* && rm -f pdos.pdos_*
gzip -f projwfc.out
grep -q "JOB DONE" pp.out && [ -f spin.cube.gz ] && [ -f pdos.tgz ] && [ -f pdos_scf.tgz ]
