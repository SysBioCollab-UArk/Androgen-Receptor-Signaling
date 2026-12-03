#!/bin/bash
#SBATCH --job-name=combination_therapy
#SBATCH --partition condo
#SBATCH --constraint harris
#SBATCH --nodes=1
#SBATCH --qos comp
#SBATCH --tasks-per-node=32
#SBATCH --time=2400:00:00
#SBATCH --export=NONE
#SBATCH -o runjob_combination_therapy_%j.out
#SBATCH -e runjob_combination_therapy_%j.err
#SBATCH --mail-type=END,FAILED,TIME_LIMIT
#SBATCH --mail-user=nabiggs@uark.edu

export OMP_NUM_THREADS=32
export CFLAGS="-std=gnu99"

module purge
export PATH=$HOME/.conda/envs/pysb_centos7/bin:$PATH

cd $SLURM_SUBMIT_DIR

export PYTHONPATH=$HOME/PyDREAM:$PYTHONPATH:$HOME/TIBD_microenvironment:$HOME

$HOME/.conda/envs/pysb_centos7/bin/python -u run_combination_therapy_experiment.py
