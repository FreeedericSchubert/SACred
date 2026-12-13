# fixed-spin-moment scan: the same HSE06-D3 SCF at the other moments (fsm<100 M>.in)
for f in fsm*.in; do
    o=${f%.in}.out
    grep -q "JOB DONE" "$o" 2>/dev/null && continue
    mpirun pw.x -nk 2 -in "$f" > "$o"
done
for f in fsm*.in; do grep -q "EXX self-consistency reached" "${f%.in}.out" && grep -q "JOB DONE" "${f%.in}.out" || exit 1; done
