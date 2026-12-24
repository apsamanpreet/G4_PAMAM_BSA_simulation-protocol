# G4 PAMAM + BSA — GROMACS simulation protocol

Parameter files and job script for the molecular dynamics simulation of a
G4.0 PAMAM dendrimer with bovine serum albumin (BSA), with a step-by-step
record of what each stage does and what it produces.

PhD work of Aman Preet Singh, Jerzy Haber Institute of Catalysis and Surface
Chemistry, Polish Academy of Sciences (ICSC PAS), Kraków.
Supervisor: Prof. Barbara Jachimska.

## Contents

| Path | What it holds |
|---|---|
| `G4_BSA_simulation_protocol_guide.md` | The protocol: every stage, its `.mdp` file, its outputs and why it is there |
| `mdp/` | The 15 parameter files used, in the order the protocol runs them |
| `mdp/not_used/` | Three parameter files present in the working directory but not used in this protocol (guide, §8) |
| `scripts/job_g4bsa.sh` | The SLURM job script |
| `scripts/new_merge.py` | Merges two `.gro` files into one system with five integrity checks |

Start with the guide. The `.mdp` filenames in `mdp/` match the stage names used
throughout it.

## Simulation summary

| Item | Value |
|---|---|
| Engine | GROMACS 2026.2 (CUDA 12.8.0) |
| Force field | CHARMM36 + TIP3P water |
| Temperature | 303.15 K (`v-rescale`) |
| Pressure | 1 bar, isotropic (`C-rescale` → `Parrinello-Rahman`) |
| Equilibration | 31.22 ns across 13 stages |
| Production | 520 ns |
| Cluster | PLGrid Athena, `plgrid-gpu-a100` |

## Checks still open

The guide's §9 lists points to confirm against the run before this record is
final — among them the `-DDPOSRES` / `#ifdef POSRES` macro name, the
`-maxwarn 1` suppressed warning, and stale comment headers in four `.mdp`
files. Settings are correct in each case; the comments are not.

## Funding and acknowledgement

This research was funded in whole or in part by the National Science Centre,
Poland (grant number 2021/41/B/ST5/02233).

We gratefully acknowledge Polish high-performance computing infrastructure
PLGrid (HPC Center: ACK Cyfronet AGH) for providing computer facilities and
support within computational grant no. PLG/2025/019041.
