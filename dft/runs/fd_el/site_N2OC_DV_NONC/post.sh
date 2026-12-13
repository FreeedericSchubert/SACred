# Fermi-Dirac SCFs, low to high T, each restarted from the previous density (same prefix, /dev/shm)
for f in fd_*.in; do      # zero-padded names: the glob runs them in T order
    o=${f%.in}.out
    grep -q "convergence has been achieved" "$o" 2>/dev/null && grep -q "JOB DONE" "$o" && continue
    mpirun pw.x -nk 2 -in "$f" > "$o"
done
for f in fd_*.in; do grep -q "convergence has been achieved" "${f%.in}.out" && grep -q "JOB DONE" "${f%.in}.out" || exit 1; done
