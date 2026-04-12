#!/bin/bash

#SBATCH --job-name=gmx_nvt
#SBATCH --output=logs/nvt/gmx_nvt_%A_%a.out
#SBATCH --error=logs/nvt/gmx_nvt_%A_%a.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=15:00:00
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#
ml gromacs

inputdir="simulations"
#replace with wherever you put your mdp files
mdploc="/n/projects/jru/public/IPython_Notebooks/mdtools/mdp_files"

cd $inputdir

gmx grompp -f "$mdploc/nvt.mdp" -c em.gro -r em.gro -p topol.top -o nvt.tpr -maxwarn 2
gmx mdrun -nb gpu -pme gpu -bonded gpu -update gpu -ntmpi 1 -ntomp 16 -pin on -pinstride 1 -deffnm nvt
#script for using only cpu:
#gmx mdrun -ntomp 16 -deffnm nvt
