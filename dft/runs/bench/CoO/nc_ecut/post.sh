# cutoff test: the same SCF at the other cutoffs (e<ecutwfc>.in)
for f in e*.in; do
    o=${f%.in}.out
    grep -q "JOB DONE" "$o" 2>/dev/null && continue
    mpirun pw.x -nk 2 -in "$f" > "$o"
done
for f in e*.in; do grep -q "convergence has been achieved" "${f%.in}.out" && grep -q "JOB DONE" "${f%.in}.out" || exit 1; done
