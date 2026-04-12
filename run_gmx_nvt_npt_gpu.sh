#!/bin/bash

#SBATCH --job-name=gmx_nvt_npt
#SBATCH --output=gmx_nvt_npt.out
#SBATCH --error=gmx_nvt_npt.err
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

#wait until "em.gro" file is present
echo "Waiting for em.gro file..."
while [ ! -f em.gro ]; do
    sleep 60
done
echo "em.gro file found. Starting NVT equilibration."

gmx grompp -f "$mdploc/nvt.mdp" -c em.gro -r em.gro -p topol.top -o nvt.tpr -maxwarn 2
gmx mdrun -nb gpu -pme gpu -bonded gpu -update gpu -ntmpi 1 -ntomp 16 -pin on -pinstride 1 -deffnm nvt

gmx grompp -f "$mdploc/npt.mdp" -c nvt.gro -r nvt.gro -t nvt.cpt -p topol.top -o npt.tpr -maxwarn 2
gmx mdrun -nb gpu -pme gpu -bonded gpu -update gpu -ntmpi 1 -ntomp 16 -pin on -pinstride 1 -deffnm npt
#gmx mdrun -ntomp 16 -deffnm npt
