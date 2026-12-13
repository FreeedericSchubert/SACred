#!/bin/bash
# Submit the single-atom-site Quantum ESPRESSO runs on Curta (SLURM). Lives in ~/sac_dft next to runs/.
#   bash submit.sh runs/graphene                  # every run directory below that has no finished SCF
#   bash submit.sh runs/graphene/Ni-S4_DV         # one motif (all its states)
#   bash submit.sh -n runs/graphene               # dry run: only list what would be submitted
# One array task per structure: Gamma-point relaxation (restarted from its last geometry when an earlier job ran
# out of time), then the 3x3x1 k-point SCF at the relaxed geometry that the energies come from.
# Curta rules (admins, 2026-12-10): directories with identical resources go into ONE job array, never as single
# jobs, and the job script must not exclude nodes (no --exclude / --nodelist).
# Directories are grouped by (NTASKS, MEM, HOURS); each group is one array. The task's directory is
# line SLURM_ARRAY_TASK_ID+1 of arrays/<tag>.txt; arrays/<array job id>.txt is a copy, used to see which
# directories are already queued. Output of each task goes to slurm.out in its run directory (SLURM's own
# messages, e.g. time limit, to arrays/logs/<job>_<task>.out).
# Cluster settings as in our earlier MoS2 runs: QE 7.1 foss (mpirun, its OpenMPI lacks SLURM PMI), OmniPath/
# PSM2 off, work files on node-local /dev/shm (Lustre writes hung pw.x).
# 16 cores and 20 GB per task (seff: ~12.5 GB, plus ~3 GB of work files in /dev/shm during the SCF): no full
# nodes, and a 6 h limit so the backfill scheduler can start the tasks in gaps. A run directory may override these
# with a `resources` file (NTASKS=, MEM=, HOURS=; the MoS2 cells), and a `gamma_only` marker skips the SCF.
# pw.x's max_seconds in relax.in (and the scf.in made from it) is set from HOURS when the task starts.
set -e
cd "$(dirname "$0")"
ROOT=$PWD
QE=QuantumESPRESSO/7.1-foss-2022a
NTASKS0=16      # defaults; a `resources` file overrides them for its own directory only
MEM0=20G
HOURS0=6
dry=""
[ "$1" = -n ] && { dry=1; shift; }
mkdir -p arrays/logs

# directories already queued or running: old single jobs (name sac_<dir>) and tasks of our arrays
queued=$(squeue -h -u "$USER" -o %j | grep '^sac_' || true)
while read -r jid task; do
    [ -f "arrays/$jid.txt" ] && queued+=$'\n'"sac_$(sed -n "$((task + 1))p" "arrays/$jid.txt" | sed 's#^runs/##' | tr / _)"
done < <(squeue -h -u "$USER" -r -n sac_array -o "%F %K" 2>/dev/null || true)

declare -A groups
for d in $(find "${@:-runs}" -name relax.in -printf "%h\n" | sort); do
    name=sac_$(echo "${d#runs/}" | tr / _)
    (cd "$d" && python3 "$ROOT/step.py" done) && { echo "$d: done"; continue; }
    grep -qxF "$name" <<< "$queued" && { echo "$d: queued or running"; continue; }
    NTASKS=$NTASKS0 MEM=$MEM0 HOURS=$HOURS0       # reset: an earlier directory's resources must not carry over
    [ -f "$d/resources" ] && eval "$(tr '\n' ' ' < "$d/resources")"
    key="$NTASKS $MEM $HOURS"
    groups[$key]+="$d"$'\n'
    [ -n "$dry" ] && echo "$d: would submit (array: $NTASKS cores, $MEM, $HOURS h)"
done

for key in "${!groups[@]}"; do
    read -r NTASKS MEM HOURS <<< "$key"
    n=$(printf "%s" "${groups[$key]}" | grep -c .)
    [ -n "$dry" ] && { echo "would submit 1 array of $n tasks: $NTASKS cores, $MEM, $HOURS h"; continue; }
    tag=$(date +%Y%m%d_%H%M%S)_${NTASKS}_${MEM}_${HOURS}
    printf "%s" "${groups[$key]}" > "arrays/$tag.txt"
    id=$(sbatch --parsable --job-name=sac_array --partition=main --qos=standard \
        --nodes=1 --ntasks=$NTASKS --mem=$MEM --time=$HOURS:00:00 --array=0-$((n - 1)) \
        --output="$ROOT/arrays/logs/%A_%a.out" <<SCRIPT
#!/bin/bash -l
d=\$(sed -n "\$((SLURM_ARRAY_TASK_ID + 1))p" $ROOT/arrays/$tag.txt)
cd $ROOT/\$d
exec > slurm.out 2>&1
echo "array \$SLURM_ARRAY_JOB_ID task \$SLURM_ARRAY_TASK_ID: \$d on \$(hostname)"
nk=1
grep -q "nspin = 2" relax.in && nk=2    # spin up/down as two pools
module load $QE
export OMP_NUM_THREADS=1 OMPI_MCA_pml=ob1 OMPI_MCA_btl=self,vader OMPI_MCA_mtl=^psm2,ofi
export OMPI_MCA_osc=^ucx,rdma OMPI_MCA_io=romio321 HDF5_USE_FILE_LOCKING=FALSE
export ESPRESSO_TMPDIR=/dev/shm/\$USER/qe_\${SLURM_ARRAY_JOB_ID}_\$SLURM_ARRAY_TASK_ID
mkdir -p \$ESPRESSO_TMPDIR; trap "rm -rf \$ESPRESSO_TMPDIR" EXIT
sed -i "s/max_seconds = [0-9]*/max_seconds = $((HOURS * 3600 - 1200))/" relax.in    # pw.x stops 20 min before the limit
step="python3 $ROOT/step.py"
if ! \$step relaxed; then
    \$step restart
    mpirun pw.x -nk \$nk -in relax.in > relax.out
fi
if [ ! -f gamma_only ]; then
    \$step relaxed && \$step scf && mpirun pw.x -nk \$nk -in scf.in > scf.out
fi
# post.sh (e.g. hp.x): runs while pw.x's files are still in /dev/shm; post.done marks it finished for step.py done
if [ -f post.sh ] && [ ! -f post.done ] && \$step pwdone; then
    bash post.sh && touch post.done
fi
SCRIPT
)
    cp "arrays/$tag.txt" "arrays/$id.txt"
    echo "array $id: $n tasks ($NTASKS cores, $MEM, $HOURS h)"
    printf "%s" "${groups[$key]}" | awk -v id="$id" '{print "  " id "_" NR-1 ": " $0}'
done
