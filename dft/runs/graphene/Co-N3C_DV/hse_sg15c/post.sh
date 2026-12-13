# free PBE-D3 SCF from the fixed-moment density, then free HSE06-D3 SCF from the PBE density (long run)
nk=1; grep -q "nspin = 2" relax.in && nk=2
left() {    # seconds left in this job (squeue %L: [D-]HH:MM:SS, MM:SS)
    squeue -h -j $SLURM_JOB_ID -o %L | awk -F'[-:]' '{n=NF; s=$n+60*$(n-1); if(n>2) s+=3600*$(n-2); if(n>3) s+=86400*$(n-3); print s}'
}
for f in pbe hse; do
    grep -q "JOB DONE" $f.out 2>/dev/null && continue
    s=$(( $(left) - 1800 )); [ $s -gt 600 ] && sed -i "s/max_seconds = [0-9]*/max_seconds = $s/" $f.in
    mpirun pw.x -nk $nk -in $f.in > $f.out
done
keep=/scratch/$USER/sac_hse/$(basename $(dirname $PWD))_$(basename $PWD)
mkdir -p $keep && cp -r $ESPRESSO_TMPDIR/pw.save $keep/ && du -sh $keep
grep -q "convergence has been achieved" pbe.out && grep -q "EXX self-consistency reached" hse.out \
    && grep -q "JOB DONE" hse.out || exit 1
