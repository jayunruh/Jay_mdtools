#!/bin/bash

#SBATCH --job-name=gmx_md
#SBATCH --output=logs/md/gmx_md_%A_%a.out
#SBATCH --error=logs/md/gmx_md_%A_%a.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=15:00:00
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#
ml gromacs

inpath="simulations"
#replace with wherever you put your mdp files
mdploc="/n/projects/jru/public/IPython_Notebooks/mdtools/mdp_files"

cd $inpath


#here's the initial md run
gmx grompp -f "$mdploc/md.mdp" -c npt.gro -t npt.cpt -p topol.top -o md_0_1.tpr -maxwarn 2
gmx mdrun -nb gpu -pme gpu -bonded gpu -update gpu -ntmpi 1 -ntomp 16 -pin on -pinstride 1 -deffnm md_0_1
#version for cpu only
#gmx mdrun -ntmpi 1 -ntomp 16 -deffnm md_0_1
