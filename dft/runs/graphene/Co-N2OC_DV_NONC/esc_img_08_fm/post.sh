nk=1; grep -q "nspin = 2" free.in && nk=2
# free.in gets the time left in the job minus 20 min (relax.in gets HOURS from submit.sh)
left=$(squeue -h -j "$SLURM_JOB_ID" -o %L 2>/dev/null | awk -F'[-:]' '{n = NF; s = $n; if (n > 1) s += 60 * $(n-1);
    if (n > 2) s += 3600 * $(n-2); if (n > 3) s += 86400 * $(n-3); print s + 0}')
[ -n "$left" ] && [ "$left" -gt 2400 ] && sed -i "s/max_seconds = [0-9]*/max_seconds = $((left - 1200))/" free.in
mpirun pw.x -nk $nk -in free.in > free.out
grep -q "convergence has been achieved" free.out && grep -q "JOB DONE" free.out
