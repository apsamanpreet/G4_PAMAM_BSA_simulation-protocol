#!/bin/bash
#SBATCH --job-name=G4BSA
#SBATCH --output=md_extension.out
#SBATCH --error=md_extension.err
#SBATCH --partition=plgrid-gpu-a100
#SBATCH --account=plgmembranesimu-gpu-a100
#SBATCH --nodes=1
#SBATCH --ntasks=12
#SBATCH --gres=gpu:1
#SBATCH --time=48:00:00

# --- Email Notifications ---
#SBATCH --mail-type=BEGIN,END,FAIL,TIME_LIMIT
#SBATCH --mail-user=csioaman@gmail.com

# Load required modules
module load GCC/14.2.0 SciPy-bundle/2025.06 OpenMPI/5.0.7 Perl/5.40.0 GROMACS/2026.2-CUDA-12.8.0

# Set directory
cd /net/tscratch/people/plgaman/nano/1dendrimer_protein

#gmx grompp -f pre_energy_minimization.mdp -p 1topol.top -c 1system_sol_ions.gro -r 1system_sol_ions.gro -n 1index.ndx -o 1pre_em.tpr -maxwarn 1
#gmx mdrun -deffnm 1pre_em

#gmx grompp -f pre_em_unrestrained.mdp -p 1topol.top -c 1pre_em.gro -r 1pre_em.gro -n 1index.ndx -o 1pre_em_unrestrained.tpr -maxwarn 1
#gmx mdrun -deffnm 1pre_em_unrestrained

#gmx grompp -f pre_em_unrestrained2.mdp -p 1topol.top -c 1pre_em_unrestrained.gro -r 1pre_em_unrestrained.gro -n 1index.ndx -o 1pre_em_unrestrained2.tpr -maxwarn 1
#gmx mdrun -deffnm 1pre_em_unrestrained2

#gmx grompp   -f nvt_equilibration10ps.mdp   -c 1pre_em_unrestrained2.gro   -r 1pre_em_unrestrained2.gro   -p 1topol.top   -n 1index.ndx   -o 1nvt_10ps.tpr -maxwarn 1
#gmx mdrun -deffnm 1nvt_10ps

#gmx grompp   -f nvt_equilibration10ps.mdp   -c 1nvt_10ps.gro   -r 1pre_em_unrestrained2.gro   -p 1topol.top   -n 1index.ndx   -o 1re_nvt_10ps.tpr -maxwarn 1
#gmx mdrun -deffnm 1re_nvt_10ps

#gmx grompp   -f nvt_100ps.mdp   -c 1re_nvt_10ps.gro   -r 1pre_em_unrestrained2.gro  -t 1re_nvt_10ps.cpt  -p 1topol.top   -n 1index.ndx   -o 1nvt_100ps.tpr -maxwarn 1
#gmx mdrun -deffnm 1nvt_100ps

#gmx grompp   -f npt_100ps.mdp   -c 1nvt_100ps.gro   -r 1pre_em_unrestrained2.gro   -t 1nvt_100ps.cpt   -p 1topol.top   -n 1index.ndx   -o 1npt_100ps.tpr -maxwarn 1
#gmx mdrun -deffnm 1npt_100ps

#gmx grompp   -f npt_1000ps.mdp   -c 1npt_100ps.gro   -r 1pre_em_unrestrained2.gro   -t 1npt_100ps.cpt   -p 1topol.top   -n 1index.ndx   -o 1npt_1000ps.tpr -maxwarn 1
#gmx mdrun -deffnm 1npt_1000ps

#gmx grompp   -f npt_5ns_restrained.mdp   -c 1npt_1000ps.gro   -r 1pre_em_unrestrained2.gro   -t 1npt_1000ps.cpt   -p 1topol.top   -n 1index.ndx   -o 1npt_5ns_restrained.tpr -maxwarn 1
#gmx mdrun -deffnm 1npt_5ns_restrained

#gmx grompp   -f npt_5ns_500.mdp   -c 1npt_5ns_restrained.gro   -r 1pre_em_unrestrained2.gro   -t 1npt_5ns_restrained.cpt   -p 1topol_500.top   -n 1index.ndx   -o 1npt_5ns_500.tpr -maxwarn 1
#gmx mdrun -deffnm 1npt_5ns_500

# Run the extension
#gmx grompp -f npt_5ns_100.mdp -c 1npt_5ns_500.gro -r 1pre_em_unrestrained2.gro -t 1npt_5ns_500.cpt -p 1topol_100.top -n 1index.ndx -o 1npt_5ns_100.tpr -maxwarn 1
#gmx mdrun -deffnm 1npt_5ns_100

#
#gmx grompp \
  -f npt_5ns_unrestrained.mdp \
  -c 1npt_5ns_100.gro \
  -t 1npt_5ns_100.cpt \
  -p 1topol.top \
  -n 1index.ndx \
  -o 1npt_5ns_unrestrained.tpr -maxwarn 1

#
#gmx mdrun -deffnm 1npt_5ns_unrestrained
#

#gmx grompp \
  -f npt_10ns_unrestrained.mdp \
  -c 1npt_5ns_unrestrained.gro \
  -t 1npt_5ns_unrestrained.cpt \
  -p 1topol.top \
  -n 1index.ndx \
  -o 1npt_10ns_unrestrained.tpr -maxwarn 1

#
#gmx mdrun -deffnm 1npt_10ns_unrestrained

#
#gmx grompp \
  -f production_20ns.mdp \
  -c 1npt_10ns_unrestrained.gro \
  -t 1npt_10ns_unrestrained.cpt \
  -p 1topol.top \
  -n 1index.ndx \
  -o 1prod_rep01_20ns.tpr -maxwarn 1
#
#gmx mdrun -deffnm 1prod_rep01_20ns

# gmx mdrun -deffnm 1prod_rep01_20ns -cpi 1prod_rep01_20ns.cpt

#gmx grompp \
  -f production_100ns.mdp \
  -c 1prod_rep01_20ns.gro \
  -t 1prod_rep01_20ns.cpt \
  -p 1topol.top \
  -n 1index.ndx \
  -o 1prod_rep01_100ns.tpr -maxwarn 1
#
#gmx mdrun -deffnm 1prod_rep01_100ns -cpi 1prod_rep01_100ns.cpt

# Extend the existing tpr by 100,000 ps (= 100 ns)
#gmx convert-tpr \
  -s 1prod_rep01_100ns.tpr \
  -extend 100000 \
  -o 1prod_rep01_200ns.tpr

# Run the extension — -cpi loads the checkpoint to continue from where it stopped
#gmx mdrun \
  -deffnm 1prod_rep01_200ns \
  -s 1prod_rep01_200ns.tpr \
  -cpi 1prod_rep01_100ns.cpt \
  -noappend


# gmx trjcat -f 1npt_5ns_100.xtc 1npt_5ns_unrestrained.xtc 1npt_10ns_unrestrained.xtc 1prod_rep01_20ns.xtc -o 1combined.xtc -cat

# Extend the existing tpr by 100,000 ps (= 100 ns)
#gmx convert-tpr \
  -s 1prod_rep01_200ns.tpr \
  -extend 100000 \
  -o 1prod_rep01_300ns.tpr

# Run the extension — -cpi loads the checkpoint to continue from where it stopped
#gmx mdrun \
  -deffnm 1prod_rep01_300ns \
  -s 1prod_rep01_300ns.tpr \
  -cpi 1prod_rep01_200ns.cpt \
  -noappend

# Extend the existing tpr by 200,000 ps (= 200 ns)
#gmx convert-tpr \
  -s 1prod_rep01_300ns.tpr \
  -extend 200000 \
  -o 1prod_rep01_500ns.tpr

# Run the extension — -cpi loads the checkpoint to continue from where it stopped
#gmx mdrun \
  -deffnm 1prod_rep01_500ns \
  -s 1prod_rep01_500ns.tpr \
  -cpi 1prod_rep01_300ns.cpt \
  -noappend
  
# gmx mdrun -deffnm 1prod_rep01_500ns -cpi 1prod_rep01_500ns_prev.cpt

gmx mdrun -deffnm 1prod_rep01_500ns -cpi 1prod_rep01_500ns.cpt -noappend -maxh 47.5



