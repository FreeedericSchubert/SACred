nk=1; grep -q "nspin = 2" relax.in && nk=2
[ -d "$ESPRESSO_TMPDIR/pw.save" ] || mpirun pw.x -nk $nk -in relax.in > eq_rerun.out
for f in disp_*.in; do
    o=${f%.in}.out
    grep -q "convergence has been achieved" "$o" 2>/dev/null && grep -q "JOB DONE" "$o" && continue
    mpirun pw.x -nk $nk -in "$f" > "$o"
done
for f in disp_*.in; do grep -q "convergence has been achieved" "${f%.in}.out" && grep -q "JOB DONE" "${f%.in}.out" || exit 1; done
