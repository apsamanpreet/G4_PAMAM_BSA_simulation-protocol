# Simulation protocol: G4 PAMAM dendrimer + BSA

**System directory:** `1dendrimer_protein`
**Job script:** `job_g4bsa.sh`
**Prepared by:** Aman (PhD candidate, ICSC PAS Kraków)
**Supervisor:** Prof. Barbara Jachimska

---

## 1. Purpose of this document

This guide records, stage by stage, how the G4 PAMAM dendrimer + bovine serum
albumin (BSA) simulation was run. For each stage it gives:

- the `.mdp` parameter file used,
- the `gmx grompp` / `gmx mdrun` commands from `job_g4bsa.sh`,
- the files produced and what each one contains,
- why the stage exists and what it contributes.

File names are reproduced exactly as they appear in the working directory.

---

## 2. Simulation set-up

| Item | Value |
|---|---|
| Solute 1 | G4 PAMAM dendrimer, 64 protonated terminal amines, 2308 atoms |
| Solute 2 | BSA, single chain, 583 residues, 9225 atoms |
| Force field | CHARMM36 (`charmm36.ff`) |
| Water model | TIP3P |
| Dendrimer parameters | CGenFF (`dendrimer.top`, `G4_PAMAM_p64_gromacs.zip`) |
| Temperature | 303.15 K |
| Pressure | 1 bar |
| MD engine | GROMACS 2026.2 (CUDA 12.8.0) |
| Cluster | PLGrid Athena, partition `plgrid-gpu-a100` |
| Resources per job | 1 node, 12 tasks, 1 × A100 GPU, 48 h wall time |

Modules loaded by the job script:

```
GCC/14.2.0  SciPy-bundle/2025.06  OpenMPI/5.0.7  Perl/5.40.0
GROMACS/2026.2-CUDA-12.8.0
```

**Total simulated time:** 31.22 ns equilibration + 520 ns production = 551.22 ns.

---

## 3. File naming conventions

| Pattern | Meaning |
|---|---|
| Leading `1` | Marks this system's outputs (`1pre_em`, `1nvt_100ps`, …) |
| `1topol.top` | Topology with the default restraint force constants |
| `1topol_500.top` / `1topol_100.top` | Same topology, weaker restraint force constants |
| `Posre_*.itp` | Position-restraint include files |
| `_prev.cpt` | The checkpoint written before the most recent one |
| `.partNNNN.` | Output of a restart run launched with `-noappend` |

### Files produced by every `gmx mdrun -deffnm NAME`

| File | Contents |
|---|---|
| `NAME.log` | Human-readable log: settings used, performance, energy summaries |
| `NAME.edr` | Binary energy file — read with `gmx energy` |
| `NAME.gro` | Final coordinates (and velocities) of the last frame |
| `NAME.cpt` | Checkpoint for restarting; holds full state including thermostat/barostat history |
| `NAME_prev.cpt` | The previous checkpoint, kept as a fallback |
| `NAME.xtc` | Compressed trajectory — written when `nstxout-compressed` is set |
| `NAME.trr` | Full-precision trajectory — written by the minimisation stages, which set no `nstxout-compressed` |

`gmx grompp` produces `NAME.tpr`, the single binary input that combines
topology, coordinates, index groups and run parameters.

---

## 4. System preparation (before `job_g4bsa.sh`)

These steps were run interactively and are not in the job script.

| Step | Command / script | Output |
|---|---|---|
| 1 | `gmx pdb2gmx` on the BSA structure (`4MinBSA1_CTER.pdb`), CHARMM36 + TIP3P | `1protein.gro`, `1topol_protein.top`, `Posre_Protein.itp` |
| 2 | Dendrimer parameters from CGenFF | `dendrimer.pdb`, `dendrimer.top`, `Posre_Dendrimer.itp` |
| 3 | `gmx editconf` — define the simulation box | `1protein_boxed.gro` |
| 4 | `new_merge.py` — combine dendrimer and protein coordinates | `system.gro` |
| 5 | `gmx solvate` — fill the box with TIP3P water | `system_solvated.gro` |
| 6 | `gmx grompp -f ions.mdp` | `ions.tpr` |
| 7 | `gmx genion` — add Na⁺ / Cl⁻ | `1system_sol_ions.gro` |
| 8 | `gmx make_ndx` — build index groups | `1index.ndx` |

### `ions.mdp`

A minimal steepest-descent set-up whose only job is to let `gmx grompp`
produce a valid `.tpr` for `gmx genion`. No dynamics are run from it.

| Setting | Value | Note |
|---|---|---|
| `integrator` | `steep` | Steepest descent |
| `emtol` | 1000.0 kJ mol⁻¹ nm⁻¹ | Loose; adequate for ion placement |
| `coulombtype` | `PME` | Particle-mesh Ewald |
| `rcoulomb` / `rvdw` | 1.2 nm | |
| `DispCorr` | `EnerPres` | Only used here, not in any later stage |

`new_merge.py` combines two `.gro` files without altering any coordinate. It
verifies that each input file's declared atom count matches its actual line
count, that box vectors agree, and that every consecutive peptide bond
C(i)→N(i+1) is shorter than 0.20 nm, before and after merging. It then re-reads
its own output to confirm the write was not corrupted.

### Index groups

`1index.ndx` defines the two groups used for temperature coupling throughout:

- `Protein_Dendrimer` — both solutes
- `Water_and_ions` — solvent and counter-ions

Coupling solutes and solvent to separate thermostats prevents the "hot solvent,
cold solute" artefact that arises when a single thermostat is applied to
components with very different numbers of degrees of freedom.

---

## 5. Settings shared by every production-quality stage

These are identical across all NVT, NPT and production `.mdp` files, so they
are listed once rather than repeated below.

| Setting | Value | Reason |
|---|---|---|
| `cutoff-scheme` | `Verlet` | Required for GPU execution |
| `nstlist` | 20 | Neighbour-list update interval |
| `rlist` | 1.2 nm | |
| `vdwtype` | `Cut-off` | |
| `vdw-modifier` | `Force-switch` | **Required by CHARMM36** — the force field was parameterised this way |
| `rvdw_switch` / `rvdw` | 1.0 / 1.2 nm | The CHARMM36 switching range |
| `coulombtype` | `PME` | |
| `rcoulomb` | 1.2 nm | |
| `fourierspacing` | 0.12 nm | PME grid spacing |
| `pbc` | `xyz` | Periodic in all directions |
| `tcoupl` | `v-rescale` | Velocity-rescaling thermostat; generates a correct canonical ensemble |
| `tc_grps` | `Protein_Dendrimer Water_and_ions` | |
| `tau_t` | 1.0, 1.0 ps | |
| `ref_t` | 303.15, 303.15 K | |
| `constraints` | `h-bonds` | Constraining bonds to hydrogen permits a 2 fs timestep |
| `constraint_algorithm` | `LINCS`, order 4, 1 iteration | |

No `DispCorr` is applied in any dynamics stage. This is correct for CHARMM36:
the force field was parameterised with force-switched van der Waals
interactions and no long-range dispersion correction, so adding one would be
inconsistent.

---

## 6. Stage-by-stage protocol

### Overview

| # | `.mdp` file | Output prefix | Ensemble | dt | Steps | Duration | Restraints |
|---|---|---|---|---|---|---|---|
| 1 | `pre_energy_minimization.mdp` | `1pre_em` | EM | — | 100 000 max | — | none |
| 2 | `pre_em_unrestrained.mdp` | `1pre_em_unrestrained` | EM | — | 100 000 max | — | none |
| 3 | `pre_em_unrestrained2.mdp` | `1pre_em_unrestrained2` | EM | — | 50 000 max | — | none |
| 4 | `nvt_equilibration10ps.mdp` | `1nvt_10ps` | NVT | 0.5 fs | 20 000 | 10 ps | on |
| 5 | `nvt_equilibration10ps.mdp` | `1re_nvt_10ps` | NVT | 0.5 fs | 20 000 | 10 ps | on |
| 6 | `nvt_100ps.mdp` | `1nvt_100ps` | NVT | 1 fs | 100 000 | 100 ps | on |
| 7 | `npt_100ps.mdp` | `1npt_100ps` | NPT | 1 fs | 100 000 | 100 ps | on |
| 8 | `npt_1000ps.mdp` | `1npt_1000ps` | NPT | 2 fs | 500 000 | 1 ns | on |
| 9 | `npt_5ns_restrained.mdp` | `1npt_5ns_restrained` | NPT | 2 fs | 2 500 000 | 5 ns | on (strongest) |
| 10 | `npt_5ns_500.mdp` | `1npt_5ns_500` | NPT | 2 fs | 2 500 000 | 5 ns | on (reduced) |
| 11 | `npt_5ns_100.mdp` | `1npt_5ns_100` | NPT | 2 fs | 2 500 000 | 5 ns | on (weakest) |
| 12 | `npt_5ns_unrestrained.mdp` | `1npt_5ns_unrestrained` | NPT | 2 fs | 2 500 000 | 5 ns | none |
| 13 | `npt_10ns_unrestrained.mdp` | `1npt_10ns_unrestrained` | NPT | 2 fs | 5 000 000 | 10 ns | none |
| 14 | `production_20ns.mdp` | `1prod_rep01_20ns` | NPT | 2 fs | 10 000 000 | 20 ns | none |
| 15 | `production_100ns.mdp` | `1prod_rep01_100ns` | NPT | 2 fs | 50 000 000 | 100 ns | none |
| 16–18 | (`gmx convert-tpr -extend`) | `…_200ns`, `…_300ns`, `…_500ns` | NPT | 2 fs | — | +400 ns | none |

Every `gmx grompp` call in the job script carries `-maxwarn 1`.

---

### Stage 1 — First energy minimisation

**Parameter file:** `pre_energy_minimization.mdp`

```bash
gmx grompp -f pre_energy_minimization.mdp -p 1topol.top \
  -c 1system_sol_ions.gro -r 1system_sol_ions.gro \
  -n 1index.ndx -o 1pre_em.tpr -maxwarn 1
gmx mdrun -deffnm 1pre_em
```

**Outputs:** `1pre_em.tpr`, `1pre_em.gro`, `1pre_em.trr`, `1pre_em.edr`, `1pre_em.log`

**What it does.** Steepest-descent minimisation removes the steric clashes left
behind by two operations: merging the dendrimer and protein coordinates, and
`gmx solvate` inserting water molecules on a lattice without regard to the
solutes' surfaces. Those clashes produce forces far larger than anything
physical. Starting molecular dynamics from such a structure would make the
integrator unstable within a few steps.

| Setting | Value | Reason |
|---|---|---|
| `integrator` | `steep` | Robust; follows the force gradient downhill |
| `emtol` | 1000.0 kJ mol⁻¹ nm⁻¹ | Deliberately loose — the goal is only to escape the pathological region |
| `emstep` | 0.001 nm | Initial step size |
| `nsteps` | 100 000 | Upper limit; the run stops when `emtol` is reached |
| `constraints` | `none` | LINCS is incompatible with the minimiser |
| `define` | *(blank)* | No position restraints are active at this stage |

**Note on `-r`.** A reference-coordinate file is supplied, but because `define`
is blank no restraint term is switched on. The flag is harmless.

---

### Stage 2 — Tighter minimisation

**Parameter file:** `pre_em_unrestrained.mdp`

```bash
gmx grompp -f pre_em_unrestrained.mdp -p 1topol.top \
  -c 1pre_em.gro -r 1pre_em.gro \
  -n 1index.ndx -o 1pre_em_unrestrained.tpr -maxwarn 1
gmx mdrun -deffnm 1pre_em_unrestrained
```

**Outputs:** `1pre_em_unrestrained.{tpr,gro,trr,edr,log}`

**What it does.** Identical to Stage 1 except that `emtol` is tightened tenfold,
from 1000 to **100 kJ mol⁻¹ nm⁻¹**. This brings the structure substantially
closer to a local energy minimum. The closer the starting point, the less
violently the system responds when velocities are assigned in Stage 4.

---

### Stage 3 — Small-step minimisation

**Parameter file:** `pre_em_unrestrained2.mdp` (its own header calls it
`em_unrestrained_rescue.mdp`)

```bash
gmx grompp -f pre_em_unrestrained2.mdp -p 1topol.top \
  -c 1pre_em_unrestrained.gro -r 1pre_em_unrestrained.gro \
  -n 1index.ndx -o 1pre_em_unrestrained2.tpr -maxwarn 1
gmx mdrun -deffnm 1pre_em_unrestrained2
```

**Outputs:** `1pre_em_unrestrained2.{tpr,gro,trr,edr,log}`

**What it does.** A safety stage. `emstep` is reduced from 0.001 to
**0.0001 nm** — ten times smaller. A smaller step converges more slowly but is
far less likely to overshoot, which is the standard remedy when a minimisation
oscillates or stalls.

**Evidence that it was not needed here.** `1pre_em_unrestrained2.edr` is 1.7 kB
and its log 21 kB, against 326 kB and 781 kB for Stage 2. The run therefore
terminated almost immediately, confirming that the Stage 2 structure was
already converged. The stage is retained in the record because it was executed.

`1pre_em_unrestrained2.gro` is the reference coordinate file (`-r`) for every
restrained stage that follows.

---

### Stage 4 — First NVT equilibration (10 ps, 0.5 fs)

**Parameter file:** `nvt_equilibration10ps.mdp`

```bash
gmx grompp -f nvt_equilibration10ps.mdp \
  -c 1pre_em_unrestrained2.gro -r 1pre_em_unrestrained2.gro \
  -p 1topol.top -n 1index.ndx -o 1nvt_10ps.tpr -maxwarn 1
gmx mdrun -deffnm 1nvt_10ps
```

**Outputs:** `1nvt_10ps.{tpr,xtc,gro,edr,cpt,log}` — 5 trajectory frames

**What it does.** The first dynamics of the protocol. Velocities are generated
from a Maxwell–Boltzmann distribution at 303.15 K, and the solvent begins to
reorganise around the two solutes, which are held in place by position
restraints.

| Setting | Value | Reason |
|---|---|---|
| `dt` | **0.0005 ps (0.5 fs)** | Very conservative. A minimised structure can still hold localised strain; a 2 fs step risks LINCS failure on the first few hundred steps |
| `nsteps` | 20 000 | 10 ps |
| `gen-vel` | `yes`, `gen-temp` 303.15, `gen-seed` −1 | Fresh random velocities |
| `continuation` | `no` | Nothing to continue from |
| `pcoupl` | `no` | Constant volume — the box is not yet allowed to change |
| `define` | `-DDPOSRES -DDPOSRES_G4` | Restrains protein and dendrimer |
| `comm_mode` | `Linear`, `comm_grps = System` | Removes whole-system drift |
| `nstxout-compressed` | 5000 → every 2.5 ps | |

**Why restraints here.** Water placed by `gmx solvate` sits on a regular lattice
and is far from its equilibrium arrangement. Allowing the solutes to move while
the solvent is still in that artificial state would let the artefact distort the
dendrimer and protein structures. The restraints hold the solutes while the
water relaxes around them.

---

### Stage 5 — Repeated NVT equilibration (10 ps, 0.5 fs)

**Parameter file:** `nvt_equilibration10ps.mdp` (the same file, used a second
time)

```bash
gmx grompp -f nvt_equilibration10ps.mdp \
  -c 1nvt_10ps.gro -r 1pre_em_unrestrained2.gro \
  -p 1topol.top -n 1index.ndx -o 1re_nvt_10ps.tpr -maxwarn 1
gmx mdrun -deffnm 1re_nvt_10ps
```

**Outputs:** `1re_nvt_10ps.{tpr,xtc,gro,edr,cpt,log}` — 5 trajectory frames

**What it does.** A second short NVT run starting from the Stage 4 coordinates,
performed to let the system settle further before the timestep is lengthened.

**This is a fresh start, not a continuation.** No checkpoint is passed (`-t` is
absent), and the `.mdp` still specifies `gen-vel = yes` with `gen-seed = -1`.
Velocities are therefore drawn again from a new random distribution at
303.15 K rather than carried over from Stage 4. Only the coordinates are
inherited. This is a legitimate way to give the system a second independent
relaxation attempt from a slightly improved structure, and it is described here
exactly as it ran.

---

### Stage 6 — Extended NVT equilibration (100 ps, 1 fs)

**Parameter file:** `nvt_100ps.mdp`

```bash
gmx grompp -f nvt_100ps.mdp -c 1re_nvt_10ps.gro \
  -r 1pre_em_unrestrained2.gro -t 1re_nvt_10ps.cpt \
  -p 1topol.top -n 1index.ndx -o 1nvt_100ps.tpr -maxwarn 1
gmx mdrun -deffnm 1nvt_100ps
```

**Outputs:** `1nvt_100ps.{tpr,xtc,gro,edr,cpt,log}` — 101 trajectory frames

**What it does.** Brings the system to a properly equilibrated temperature over
100 ps, at double the previous timestep.

| Setting | Value | Reason |
|---|---|---|
| `dt` | **0.001 ps (1 fs)** | Doubled, now that the structure has survived 20 ps |
| `nsteps` | 100 000 | 100 ps |
| `continuation` | `yes`, `gen-vel` `no` | First stage to inherit velocities, via `-t 1re_nvt_10ps.cpt` |
| `comm_mode` | **`none`** | See below |
| `pcoupl` | `no` | Still constant volume |

**Why `comm_mode = none`.** Position restraints anchor atoms to fixed
coordinates in the box frame. Removing centre-of-mass motion at the same time
would work against those restraints, since the two act on the same degrees of
freedom. All restrained stages from here on use `comm_mode = none`; it is
restored once the restraints are released (Stage 12).

**What to check in the output.** Temperature should reach 303.15 K and stay
there:

```bash
echo Temperature | gmx energy -f 1nvt_100ps.edr -o temp_nvt_100ps.xvg
```

---

### Stage 7 — First NPT equilibration (100 ps, 1 fs)

**Parameter file:** `npt_100ps.mdp`

```bash
gmx grompp -f npt_100ps.mdp -c 1nvt_100ps.gro \
  -r 1pre_em_unrestrained2.gro -t 1nvt_100ps.cpt \
  -p 1topol.top -n 1index.ndx -o 1npt_100ps.tpr -maxwarn 1
gmx mdrun -deffnm 1npt_100ps
```

**Outputs:** `1npt_100ps.{tpr,xtc,gro,edr,cpt,log}` — 101 trajectory frames

**What it does.** Introduces pressure coupling for the first time. The box
volume and the solvent density adjust to 1 bar. Water placed by `gmx solvate`
is generally not at the correct density, and this is the stage that corrects it.

| Setting | Value | Reason |
|---|---|---|
| `pcoupl` | **`C-rescale`** | Stochastic cell-rescaling barostat. Chosen for this stage because it is stable when starting from a non-equilibrated box |
| `pcoupltype` | `isotropic` | All three box dimensions scale together — correct for a solute-in-water system with no interface |
| `tau_p` | 2.0 ps | |
| `ref_p` | 1.0 bar | |
| `compressibility` | 4.5 × 10⁻⁵ bar⁻¹ | Isothermal compressibility of water |
| `refcoord_scaling` | **`com`** | See below |
| `dt` | 0.001 ps | Still 1 fs while the box is changing |

**Why `refcoord_scaling = com` matters.** When the barostat rescales the box,
the restraint reference coordinates must be rescaled with it. Without this
setting the reference positions stay fixed while the box shrinks around them,
so the restraints and the barostat pull against each other and the system is
driven to the wrong density. This setting is present in every restrained NPT
stage.

---

### Stage 8 — NPT at the production timestep (1 ns, 2 fs)

**Parameter file:** `npt_1000ps.mdp`

```bash
gmx grompp -f npt_1000ps.mdp -c 1npt_100ps.gro \
  -r 1pre_em_unrestrained2.gro -t 1npt_100ps.cpt \
  -p 1topol.top -n 1index.ndx -o 1npt_1000ps.tpr -maxwarn 1
gmx mdrun -deffnm 1npt_1000ps
```

**Outputs:** `1npt_1000ps.{tpr,xtc,gro,edr,cpt,log}` — 501 trajectory frames

**What it does.** Identical conditions to Stage 7, with the timestep raised to
**2 fs** — the value used for the rest of the protocol — and the duration
extended to 1 ns. Running 1 ns here confirms that the system is stable at 2 fs
before committing to the long restrained runs.

| Setting | Value |
|---|---|
| `dt` | 0.002 ps (2 fs) |
| `nsteps` | 500 000 → 1 ns |
| `nstxout-compressed` | 1000 → every 2 ps |

**What to check.** Density and box volume should both have plateaued:

```bash
echo Density | gmx energy -f 1npt_1000ps.edr -o density_npt_1000ps.xvg
echo Volume  | gmx energy -f 1npt_1000ps.edr -o volume_npt_1000ps.xvg
```

---

### Stages 9–11 — Stepwise release of the position restraints

These three stages are the core of the equilibration strategy and are best
understood together.

**Parameter files:** `npt_5ns_restrained.mdp`, `npt_5ns_500.mdp`,
`npt_5ns_100.mdp`

```bash
# Stage 9
gmx grompp -f npt_5ns_restrained.mdp -c 1npt_1000ps.gro \
  -r 1pre_em_unrestrained2.gro -t 1npt_1000ps.cpt \
  -p 1topol.top -n 1index.ndx -o 1npt_5ns_restrained.tpr -maxwarn 1
gmx mdrun -deffnm 1npt_5ns_restrained

# Stage 10
gmx grompp -f npt_5ns_500.mdp -c 1npt_5ns_restrained.gro \
  -r 1pre_em_unrestrained2.gro -t 1npt_5ns_restrained.cpt \
  -p 1topol_500.top -n 1index.ndx -o 1npt_5ns_500.tpr -maxwarn 1
gmx mdrun -deffnm 1npt_5ns_500

# Stage 11
gmx grompp -f npt_5ns_100.mdp -c 1npt_5ns_500.gro \
  -r 1pre_em_unrestrained2.gro -t 1npt_5ns_500.cpt \
  -p 1topol_100.top -n 1index.ndx -o 1npt_5ns_100.tpr -maxwarn 1
gmx mdrun -deffnm 1npt_5ns_100
```

**Outputs:** `1npt_5ns_restrained.*`, `1npt_5ns_500.*`, `1npt_5ns_100.*` —
501 trajectory frames each, 5 ns each.

**The three `.mdp` files are byte-identical in content.** Every setting is the
same: 2 fs, 5 ns, C-rescale, `refcoord_scaling = com`, `comm_mode = none`,
`define = -DDPOSRES -DDPOSRES_G4`. They are kept as three separate files purely
so that the job script reads clearly, one file per stage.

**The restraint strength is changed through the topology, not the `.mdp`:**

| Stage | Topology passed to `-p` | Restraint include files | Nominal force constant |
|---|---|---|---|
| 9 | `1topol.top` | `Posre_Protein.itp`, `Posre_Dendrimer.itp` | strongest |
| 10 | `1topol_500.top` | `Posre_Protein_500.itp`, `Posre_Dendrimer_500.itp` | 500 kJ mol⁻¹ nm⁻² |
| 11 | `1topol_100.top` | `Posre_Protein_100.itp`, `Posre_Dendrimer_100.itp` | 100 kJ mol⁻¹ nm⁻² |

**Why release gradually.** Removing restraints in a single step converts the
restraint potential energy into kinetic energy all at once, which can produce a
structural jolt and, in the worst case, a local unfolding event that is purely
an artefact of the protocol. Stepping the force constant down and allowing 5 ns
at each level lets the solutes relax into the surrounding solvent progressively.
This matters here in particular because the dendrimer carries +64 e: its
terminal amines and the protein surface need time to establish a realistic
electrostatic arrangement.

---

### Stage 12 — First unrestrained NPT (5 ns)

**Parameter file:** `npt_5ns_unrestrained.mdp`

```bash
gmx grompp -f npt_5ns_unrestrained.mdp -c 1npt_5ns_100.gro \
  -t 1npt_5ns_100.cpt -p 1topol.top -n 1index.ndx \
  -o 1npt_5ns_unrestrained.tpr -maxwarn 1
gmx mdrun -deffnm 1npt_5ns_unrestrained
```

**Outputs:** `1npt_5ns_unrestrained.{tpr,xtc,gro,edr,cpt,log}` — 501 frames

**What it does.** The first stage in which both solutes move freely.

| Change from Stage 11 | Value | Reason |
|---|---|---|
| `define` | *(blank)* | All position restraints removed |
| `comm_mode` | `Linear`, `comm_grps = System` | Restored, because nothing now anchors the system in absolute space. Without it the whole system slowly drifts, which contaminates diffusion measurements |
| `-r` flag | absent | No reference coordinates are needed once restraints are off |
| `pcoupl` | `C-rescale`, `tau_p` 2.0 | Still the equilibration barostat |

---

### Stage 13 — Final unrestrained NPT (10 ns)

**Parameter file:** `npt_10ns_unrestrained.mdp`

```bash
gmx grompp -f npt_10ns_unrestrained.mdp -c 1npt_5ns_unrestrained.gro \
  -t 1npt_5ns_unrestrained.cpt -p 1topol.top -n 1index.ndx \
  -o 1npt_10ns_unrestrained.tpr -maxwarn 1
gmx mdrun -deffnm 1npt_10ns_unrestrained
```

**Outputs:** `1npt_10ns_unrestrained.{tpr,xtc,gro,edr,cpt,log}` — 1001 frames

**What it does.** The last equilibration stage, and the first run under exactly
the conditions production will use.

| Change from Stage 12 | Value | Reason |
|---|---|---|
| `pcoupl` | **`Parrinello-Rahman`** | Generates a true NPT ensemble. It is introduced only now because it can oscillate badly if started from a box that is not already well equilibrated |
| `tau_p` | 5.0 ps | Longer coupling time, appropriate for Parrinello-Rahman |
| `nsteps` | 5 000 000 → 10 ns | |

**Why this stage is separate from production.** Switching barostat introduces a
transient while the new barostat's internal variables settle. Running 10 ns
here means that transient is contained in equilibration rather than
contaminating the production trajectory.

---

### Stage 14 — Production, first segment (20 ns)

**Parameter file:** `production_20ns.mdp`

```bash
gmx grompp -f production_20ns.mdp -c 1npt_10ns_unrestrained.gro \
  -t 1npt_10ns_unrestrained.cpt -p 1topol.top -n 1index.ndx \
  -o 1prod_rep01_20ns.tpr -maxwarn 1
gmx mdrun -deffnm 1prod_rep01_20ns
```

**Outputs:** `1prod_rep01_20ns.{tpr,xtc,gro,edr,cpt,log}` — 2001 frames

**What it does.** The first production data. All settings match Stage 13 apart
from the run length and a reduced energy-output frequency.

| Setting | Value |
|---|---|
| `nsteps` | 10 000 000 → 20 ns |
| `nstxout-compressed` | 5000 → one frame every 10 ps |
| `compressed-x-precision` | 1000 (0.001 nm) |
| `nstxout` / `nstvout` / `nstfout` | 0 — no full-precision trajectory, to limit file size |
| `nstcalcenergy` / `nstenergy` / `nstlog` | 1000 → every 2 ps |

A restart line is present in the script for this stage:

```bash
gmx mdrun -deffnm 1prod_rep01_20ns -cpi 1prod_rep01_20ns.cpt
```

---

### Stage 15 — Production, main segment (100 ns)

**Parameter file:** `production_100ns.mdp`

```bash
gmx grompp -f production_100ns.mdp -c 1prod_rep01_20ns.gro \
  -t 1prod_rep01_20ns.cpt -p 1topol.top -n 1index.ndx \
  -o 1prod_rep01_100ns.tpr -maxwarn 1
gmx mdrun -deffnm 1prod_rep01_100ns -cpi 1prod_rep01_100ns.cpt
```

**Outputs:** `1prod_rep01_100ns.{tpr,xtc,gro,edr,cpt,log}` — 10 001 frames,
`.xtc` ≈ 10.1 GB

`production_100ns.mdp` is identical to `production_20ns.mdp` except for
`nsteps` (50 000 000 → 100 ns).

---

### Stages 16–18 — Production extensions (to 520 ns)

Rather than writing a new `.mdp` file, each extension reuses the previous
`.tpr` and simply moves its end point. This guarantees that every setting is
unchanged across the whole production run.

```bash
# to 200 ns
gmx convert-tpr -s 1prod_rep01_100ns.tpr -extend 100000 -o 1prod_rep01_200ns.tpr
gmx mdrun -deffnm 1prod_rep01_200ns -s 1prod_rep01_200ns.tpr \
  -cpi 1prod_rep01_100ns.cpt -noappend

# to 300 ns
gmx convert-tpr -s 1prod_rep01_200ns.tpr -extend 100000 -o 1prod_rep01_300ns.tpr
gmx mdrun -deffnm 1prod_rep01_300ns -s 1prod_rep01_300ns.tpr \
  -cpi 1prod_rep01_200ns.cpt -noappend

# to 500 ns
gmx convert-tpr -s 1prod_rep01_300ns.tpr -extend 200000 -o 1prod_rep01_500ns.tpr
gmx mdrun -deffnm 1prod_rep01_500ns -s 1prod_rep01_500ns.tpr \
  -cpi 1prod_rep01_300ns.cpt -noappend
```

`-extend` takes picoseconds: 100 000 ps = 100 ns, 200 000 ps = 200 ns.

**Why `-noappend`.** It directs each restart to a new numbered set of files
(`.part0003.xtc`, `.part0004.xtc`, …) rather than appending to the existing
ones. Appending is faster to manage but risks corrupting a multi-gigabyte
trajectory if a job is killed mid-write. Separate parts can be verified
individually and concatenated afterwards.

**Segments on disk:**

| File | Simulated interval |
|---|---|
| `1prod_rep01_100ns.xtc` | 0 – 100 ns |
| `1prod_rep01_200ns.part0003.xtc` | 100 – 200 ns |
| `1prod_rep01_300ns.part0004.xtc` | 200 – 300 ns |
| `1prod_rep01_500ns.part0005.xtc` | 300 – ~473 ns |
| `1prod_rep01_500ns.part0006.xtc` | ~473 – 500 ns |

The last line of `job_g4bsa.sh` — the only line not commented out — is the
restart that produced `part0006`:

```bash
gmx mdrun -deffnm 1prod_rep01_500ns -cpi 1prod_rep01_500ns.cpt -noappend -maxh 47.5
```

`-maxh 47.5` tells `mdrun` to stop cleanly and write a checkpoint after
47.5 hours, just inside the 48-hour wall-time limit. Without it the scheduler
kills the job and the final checkpoint may be lost.

---

## 7. Post-processing

Trajectory concatenation (commented in the job script, run separately):

```bash
gmx trjcat -f 1npt_5ns_100.xtc 1npt_5ns_unrestrained.xtc \
  1npt_10ns_unrestrained.xtc 1prod_rep01_20ns.xtc -o 1combined.xtc -cat
```

Resulting combined files: `1combined.xtc`, `1combined.edr`,
`1combined_500ns.xtc`, `traj.xtc`.

Analysis scripts in the directory: `md_analysis_all.py`, `rmsf_report.py`,
`combine_energy.py`, `binding_pairs_analyzer.py`, `dendrimer_analysis.py`.

---

## 8. Parameter files present but not used

Three `.mdp` files are in the directory with no corresponding output, and were
not executed in this protocol:

| File | Would have done | Why it is unused |
|---|---|---|
| `energy_minimization_sys.mdp` | Minimisation with `emtol = 100`, `emstep = 0.01`. Its `freezegrps = Protein` / `freezedim` lines are commented out | Superseded by `pre_energy_minimization.mdp` and `pre_em_unrestrained.mdp` |
| `nvt_transition_1ns.mdp` | 1 ns unrestrained NVT | Not required; the protocol moved from restrained NPT directly to unrestrained NPT |
| `nvt_production_20ns.mdp` | 20 ns unrestrained **NVT** production | `production_20ns.mdp` (NPT) was used instead |

No output file in the directory matches any of these three.

---

## 9. Verification before submission

The following should be confirmed and, where appropriate, the output retained.

### 9.1 Confirm the position restraints were active

`define = -DDPOSRES -DDPOSRES_G4` defines the preprocessor macros `DPOSRES` and
`DPOSRES_G4` (the first `D` is the define flag). The `#ifdef` guards in
`1topol.top` must therefore read `#ifdef DPOSRES`, **not** the `#ifdef POSRES`
that `gmx pdb2gmx` writes by default. If the guards were left as `POSRES`, no
restraint would have been applied in Stages 4–11.

```bash
grep -n "ifdef" 1topol.top
```

A definitive check is whether a restraint energy term exists in a restrained
stage's energy file:

```bash
echo "Position Rest." | gmx energy -f 1npt_5ns_500.edr -o posres_check.xvg
```

If the term is listed and non-zero, the restraints were active. If `gmx energy`
reports no such term, they were not, and the three-stage release in Stages 9–11
had no effect.

### 9.2 Record the suppressed warning

Every `gmx grompp` call uses `-maxwarn 1`. The warning that was being suppressed
should be stated explicitly in the record. Recover it by re-running one `grompp`
command without the flag:

```bash
gmx grompp -f npt_5ns_restrained.mdp -c 1npt_1000ps.gro \
  -r 1pre_em_unrestrained2.gro -t 1npt_1000ps.cpt \
  -p 1topol.top -n 1index.ndx -o /dev/null
```

### 9.3 Stale comments in the `.mdp` files

Almost every `.mdp` header describes a different system:

- headers read `BSA + POPC/POPS membrane` or `BSA + POPC/POPS bilayer`;
  there is no membrane in this system,
- several describe the pressure coupling as `semi-isotropic` while the actual
  setting is `pcoupltype = isotropic`,
- `npt_1000ps.mdp` still carries the header `npt_100ps.mdp`,
- `nvt_equilibration10ps.mdp` says `Protein is frozen via freezegrps below`,
  but those lines are commented out.

The **settings are correct for this system** — `isotropic` coupling is the right
choice with no interface present, and `tc_grps = Protein_Dendrimer` is correct.
Only the comments are wrong, carried over from the membrane project. An auditor
reading the files will notice. Correcting the headers before submission is
advisable; doing so changes no simulation parameter.

### 9.4 Comment arithmetic that does not match

| File | Comment says | Actual value |
|---|---|---|
| `nvt_equilibration10ps.mdp` | frame every 5 ps | 5000 × 0.0005 = **2.5 ps** |
| `npt_1000ps.mdp` | frame every 1 ps | 1000 × 0.002 = **2 ps** |
| `production_20ns.mdp` | energy every 1 ps | 1000 × 0.002 = **2 ps** |
| `production_100ns.mdp` | energy every 1 ps | 1000 × 0.002 = **2 ps** |

The intervals above in this guide are the computed values. Each was confirmed
against the frame counts implied by the trajectory file sizes on disk.

### 9.5 Total simulated time

Production is **520 ns**, not 500 ns: the 20 ns of Stage 14 precedes the 500 ns
that the extension chain built up. Whichever figure is reported, it should be
stated consistently across the thesis, any manuscript and this record.

### 9.6 Topology modification dates

`1topol.top`, `1topol_500.top` and `1topol_100.top` were last written on
29 July, whereas the equilibration stages ran on 22–23 July. The files may have
been touched after the runs. The `.tpr` files hold what was actually used, and
the parameters can be recovered from them:

```bash
gmx dump -s 1npt_5ns_500.tpr -om used_1npt_5ns_500.mdp > /dev/null
```

Comparing that output against `npt_5ns_500.mdp` confirms the record.

---

## 10. Funding and acknowledgement

This research was funded in whole or in part by the National Science Centre,
Poland (grant number 2021/41/B/ST5/02233).

We gratefully acknowledge Polish high-performance computing infrastructure
PLGrid (HPC Center: ACK Cyfronet AGH) for providing computer facilities and
support within computational grant no. PLG/2025/019041.
