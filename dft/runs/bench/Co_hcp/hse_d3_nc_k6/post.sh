# k correction: PBE-D3 SCF at the HSE k mesh and at the stage-1 mesh, same geometry
for f in pbe_khse.in pbe_kdense.in; do
    o=${f%.in}.out
    grep -q "JOB DONE" "$o" 2>/dev/null && continue
    mpirun pw.x -nk 2 -in "$f" > "$o"
done
for f in pbe_khse.in pbe_kdense.in; do grep -q "convergence has been achieved" "${f%.in}.out" && grep -q "JOB DONE" "${f%.in}.out" || exit 1; done
