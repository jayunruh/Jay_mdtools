#!/bin/bash

#SBATCH --job-name=gmx_trjconv
#SBATCH --output=gmx_trjconv.out
#SBATCH --error=gmx_trjconv.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=15:00:00

ml gromacs

#here we select the protein (group 1) for centering and output the whole system (group 0)
#the <<EOF allows for lined responses to interactive queries until EOF

gmx trjconv -s md_10.tpr -f md_10.xtc -o md_10_noPBC.xtc -skip 10 -pbc mol -center <<EOF
1
0
EOF
