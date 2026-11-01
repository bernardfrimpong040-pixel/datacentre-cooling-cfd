#!/bin/bash 
#SBATCH -p hamsi
#SBATCH -A eurocc7
#SBATCH -J 1doorClosed
#SBATCH -N 1
#SBATCH --ntasks-per-node=56
#SBATCH --time=03-00:00:0
#SBATCH --workdir=/truba/home/mkuzay/CfdSim//1/case
#SBATCH --output=/truba/home/mkuzay/CfdSim//1/case/slurm-%j.out
#SBATCH --error=/truba/home/mkuzay/CfdSim//1/case/slurm-%j.err
#SBATCH --mail-user=(removed in this copy)
#SBATCH --mail-type=ALL

module load centos7.3/comp/gcc/7
source /truba/home/mkuzay/OpenFOAM/OpenFOAM-8/etc/bashrc

./Allrun

