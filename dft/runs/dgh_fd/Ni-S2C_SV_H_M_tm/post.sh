nk=1; grep -q "nspin = 2" relax.in && nk=2
S=$ESPRESSO_TMPDIR
grep -q "convergence has been achieved" relax.out || { echo "equilibrium SCF not converged"; exit 1; }
m0=$(grep "total magnetization" relax.out | tail -1 | awk '{print $4}')
mkdir -p "$S/eq_save" && cp "$S"/pw.save/* "$S/eq_save/"
for f in disp_*.in; do
    o=${f%.in}.out
    grep -q "convergence has been achieved" "$o" 2>/dev/null && grep -q "JOB DONE" "$o" && continue
    cp "$S"/eq_save/* "$S/pw.save/"
    mpirun pw.x -nk $nk -in "$f" > "$o"
    m=$(grep "total magnetization" "$o" | tail -1 | awk '{print $4}')
    [ -n "$m0" ] && awk -v a="$m" -v b="$m0" 'BEGIN { d = a - b; exit !(d > 0.05 || d < -0.05) }' \
        && echo "$f: total magnetization $m vs equilibrium $m0"
done
for f in disp_*.in; do grep -q "convergence has been achieved" "${f%.in}.out" && grep -q "JOB DONE" "${f%.in}.out" || exit 1; done
