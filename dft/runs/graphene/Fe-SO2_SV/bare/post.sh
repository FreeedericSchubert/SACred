# free 3x3x1 SCF from the density of the fixed-moment SCF (scf_tot_mag), in the same job (/dev/shm)
nk=1; grep -q "nspin = 2" relax.in && nk=2
grep -q tot_magnetization scf.in || exit 1
mv scf.out scf_fixed.out
sed -e '/tot_magnetization/d' -e "s/^&ELECTRONS$/&\n  startingpot = 'file'/" scf.in > scf_free.in
mpirun pw.x -nk $nk -in scf_free.in > scf.out
grep -q "convergence has been achieved" scf.out
