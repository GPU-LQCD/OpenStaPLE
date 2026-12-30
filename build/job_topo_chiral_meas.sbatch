#!/bin/bash
# topo_chiral_meas on Leonardo Booster: one independent stream per GPU (see doc/topo_chiral_meas.md).
# Each stream processes the configurations of one directory/prefix and appends to its own output files;
# resubmitting the job continues where the previous one stopped (--append, <out>.done).
# For lattices that need several GPUs, use one stream with srun -n NRANKS_D3 instead.
#SBATCH --account=INF26_npqcd
#SBATCH --partition=boost_usr_prod
#SBATCH --time=24:00:00
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=4
#SBATCH --cpus-per-task=8
#SBATCH --gres=gpu:4
#SBATCH --job-name=topochiral
#SBATCH --output=log_%x_%j.out

BUILD=/path/to/OpenStaPLE/build_L32T8_1r                 # build directory with src/topo_chiral_meas
STREAMS=(/path/to/run1/stored_conf /path/to/run2/stored_conf /path/to/run3/stored_conf /path/to/run4/stored_conf)
NT=8                                                     # temporal extent: t = Nt^2 / 10 is tau_f T^2 = 0.1
TMAX=$(awk -v n=$NT 'BEGIN{print n*n/10}')
EVERY=$(awk -v n=$NT 'BEGIN{print n*n/160}')             # 16 flow times up to TMAX
MAXTIME=$(( 24*3600 - 900 ))                             # stop 15 min before the end of the job

module purge
module load profile/base nvhpc/24.5 hpcx-mpi/2.19
cd $SLURM_SUBMIT_DIR
[ -f input ] || { echo "no input file in $PWD"; exit 1; }
LOCVOL=$(awk '/^LOC_N[0-3] /{v = (v ? v : 1) * $2} END{print v}' $BUILD/geom_defines.txt)
export PGI_ACC_BUFFERSIZE=$((576 * LOCVOL))
export NVCOMPILER_ACC_BUFFERSIZE=$PGI_ACC_BUFFERSIZE

for i in "${!STREAMS[@]}"; do
	srun -n 1 -c $SLURM_CPUS_PER_TASK --gres=gpu:1 --exact $BUILD/src/topo_chiral_meas input --conf ${STREAMS[$i]} \
		--flow-tmax $TMAX --flow-every $EVERY --qdefs clover,imp2 \
		--nev 4 --nev-q 4 --nsrc 32 --deflate \
		--out stream$i --append --max-time $MAXTIME -v 0 > log_stream$i.txt 2>&1 &
done
wait
# analysis: module load python/3.11.7; python3 scripts/topo_chiral_analysis.py stream0 stream1 stream2 stream3 --tT2 0.1 --scan
