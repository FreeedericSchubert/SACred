nk=1; grep -q "nspin = 2" relax.in && nk=2
S=$ESPRESSO_TMPDIR
if [ ! -d "$S/eq_rho" ]; then
    [ -d "$S/pw.save" ] || mpirun pw.x -nk $nk -in relax.in > eq_rerun.out
    mpirun pw.x -nk $nk -in eq_free.in > eq_free.out
    grep -q "convergence has been achieved" eq_free.out || exit 1
    m=$(grep "total magnetization" eq_free.out | tail -1 | awk '{print $4}')
    awk -v m="$m" -v t="0.62" 'BEGIN { a = m < 0 ? -m : m; exit !(a > t - 0.05 && a < t + 0.05) }' \
        || { echo "eq_free: total magnetization $m, not the S0 state (|m| 0.62)"; exit 1; }
    mkdir -p "$S/eq_rho.tmp" && cp "$S"/pw.save/charge-density.* "$S/eq_rho.tmp/" && mv "$S/eq_rho.tmp" "$S/eq_rho"
fi
for f in disp_*.in; do
    o=${f%.in}.out
    grep -q "convergence has been achieved" "$o" 2>/dev/null && grep -q "JOB DONE" "$o" && continue
    cp "$S"/eq_rho/* "$S/pw.save/"
    mpirun pw.x -nk $nk -in "$f" > "$o"
done
for f in disp_*.in; do grep -q "convergence has been achieved" "${f%.in}.out" && grep -q "JOB DONE" "${f%.in}.out" || exit 1; done
