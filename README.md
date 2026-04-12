# Jay_mdtools
Scripts, tutorials, and jupyter notebooks for molecular dynamics in GROMACS.

Included files:

*md_analysis.ipynb*: Notebook for trajectory analysis with MDAnalysis (depends on jpdbtools2.py).

*md_analysis_utils.py*: Helper functions for MDAnalysis (depends on jpdbtools2.py).

*run_gmx_nvt_gpu.sh*: Slurm script to run the NVT step of MD.

*run_gmx_npt_gpu.sh*: Slurm script to run the NPT step of MD.

*run_gmx_md_gpu.sh*: Slurm script to run 1 ns of MD.

*run_trjconv.sh*: Slurm script to run align the trajectory across periodic boundary conditions with trjconv.

*run_gmx_nvt_npt_gpu.sh*: Slurm script to run both NVT and NPT together.  Waits for the em.gro file to appear after minimization.

### Installation

To install, first install the Jay_pdbtool repo (ideally in a conda or pip environment):
```bash
pip install git+https://github.com/jayunruh/Jay_pdbtools
```
Then install this repo:
```bash
pip install git+https://github.com/jayunruh/Jay_mdtools
```