# free PBE-D3 SCF from the fixed-moment density, then free HSE06-D3 SCF from the PBE density
nk=1; grep -q "nspin = 2" relax.in && nk=2
for f in pbe hse; do
    grep -q "JOB DONE" $f.out 2>/dev/null && continue
    mpirun pw.x -nk $nk -in $f.in > $f.out
done
grep -q "convergence has been achieved" pbe.out && grep -q "EXX self-consistency reached" hse.out \
    && grep -q "JOB DONE" hse.out || exit 1
