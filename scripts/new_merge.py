#!/usr/bin/env python3
"""
new_merge.py — Robust GRO file merger (e.g. protein + membrane)

Merges two GRO files into one system WITHOUT touching any coordinates.
Includes strict validation to catch corruption BEFORE you waste time on EM/MD:

  1. Confirms each input file's declared atom count matches its actual
     line count (catches truncated/corrupted input files).
  2. Confirms box vectors match between the two files (or clearly warns).
  3. Writes the merged file with a verified, correct total atom count.
  4. Re-reads the merged output and independently re-counts atoms to
     confirm the write was not corrupted.
  5. Runs a backbone continuity check on the protein portion: for every
     consecutive residue pair, confirms the peptide bond distance
     (C of residue i -> N of residue i+1) is physically reasonable
     (default max 0.20 nm). This is the exact kind of break that
     caused the earlier 8 nm C-O jump.

Usage:
    python3 new_merge.py file1.gro file2.gro output.gro
    python3 new_merge.py file1.gro file2.gro output.gro --peptide-cutoff 0.20

Order of file1/file2 does not matter for correctness — file1 is written first.
"""

import sys
import argparse


def parse_gro(filename):
    with open(filename, 'r') as f:
        lines = f.readlines()

    if len(lines) < 3:
        raise ValueError(f"'{filename}' is too short to be a valid GRO file.")

    title = lines[0].rstrip('\n')
    try:
        declared_natoms = int(lines[1].strip())
    except ValueError:
        raise ValueError(f"'{filename}' line 2 is not a valid atom count: {lines[1]!r}")

    atom_lines = lines[2:2 + declared_natoms]
    actual_natoms = len(atom_lines)

    if actual_natoms != declared_natoms:
        raise ValueError(
            f"'{filename}' is CORRUPTED or TRUNCATED:\n"
            f"  Declared atom count (line 2): {declared_natoms}\n"
            f"  Actual atom lines found     : {actual_natoms}\n"
            f"  This file cannot be trusted — regenerate it before merging."
        )

    if len(lines) <= 2 + declared_natoms:
        raise ValueError(f"'{filename}' is missing its box-vector line at the end.")

    box_line = lines[2 + declared_natoms].rstrip('\n')
    try:
        box = [float(v) for v in box_line.split()]
    except ValueError:
        raise ValueError(f"'{filename}' has an invalid box-vector line: {box_line!r}")

    if len(box) < 3:
        raise ValueError(f"'{filename}' box-vector line has fewer than 3 values: {box_line!r}")

    return title, declared_natoms, atom_lines, box


def dist(x1, y1, z1, x2, y2, z2):
    return ((x1-x2)**2 + (y1-y2)**2 + (z1-z2)**2) ** 0.5


def parse_atom_line(line):
    resnum  = line[0:5].strip()
    resname = line[5:10].strip()
    atname  = line[10:15].strip()
    atnum   = line[15:20].strip()
    x = float(line[20:28])
    y = float(line[28:36])
    z = float(line[36:44])
    return resnum, resname, atname, atnum, x, y, z


def check_protein_backbone(atom_lines, cutoff, source_label):
    """
    Check C(i) -> N(i+1) peptide bond continuity for sequential protein
    residues found in atom_lines (in file order). Returns a list of
    problems found (empty list = clean).
    """
    parsed = [parse_atom_line(l) for l in atom_lines]

    backbone_C = [(i, p) for i, p in enumerate(parsed) if p[2] == 'C']
    backbone_N = [(i, p) for i, p in enumerate(parsed) if p[2] == 'N']

    problems = []
    n_idx = 0
    for c_line_idx, c_atom in backbone_C:
        resnum_c, resname_c, atname_c, atnum_c, xc, yc, zc = c_atom

        # advance N pointer to the first N atom after this C in file order
        while n_idx < len(backbone_N) and backbone_N[n_idx][0] < c_line_idx:
            n_idx += 1
        if n_idx >= len(backbone_N):
            break

        n_line_idx, n_atom = backbone_N[n_idx]
        resnum_n, resname_n, atname_n, atnum_n, xn, yn, zn = n_atom

        try:
            if int(resnum_n) == int(resnum_c) + 1:
                d = dist(xc, yc, zc, xn, yn, zn)
                if d > cutoff:
                    problems.append({
                        'source': source_label,
                        'res_c': f"{resname_c}{resnum_c}", 'atnum_c': atnum_c,
                        'res_n': f"{resname_n}{resnum_n}", 'atnum_n': atnum_n,
                        'distance': d
                    })
        except ValueError:
            pass  # non-numeric resnum, skip (not a protein residue)

    return problems


def main():
    parser = argparse.ArgumentParser(description="Robust GRO file merger with validation.")
    parser.add_argument('file1', help="First GRO file (e.g. membrane.gro)")
    parser.add_argument('file2', help="Second GRO file (e.g. protein.gro)")
    parser.add_argument('output', help="Output merged GRO filename")
    parser.add_argument('--peptide-cutoff', type=float, default=0.20,
                         help="Max allowed C(i)->N(i+1) peptide bond distance in nm (default: 0.20)")
    parser.add_argument('--box-tol', type=float, default=1e-3,
                         help="Tolerance for box vector mismatch warning (default: 0.001 nm)")
    args = parser.parse_args()

    print("\n" + "=" * 70)
    print("  new_merge.py — Robust GRO Merger")
    print("=" * 70)

    # --- Step 1: parse and validate both input files ---
    print(f"\n[1/5] Reading and validating '{args.file1}' ...")
    try:
        title1, n1, atoms1, box1 = parse_gro(args.file1)
    except ValueError as e:
        print(f"\nFAILED: {e}\n")
        sys.exit(1)
    print(f"      OK — {n1} atoms confirmed, box = {box1}")

    print(f"\n[2/5] Reading and validating '{args.file2}' ...")
    try:
        title2, n2, atoms2, box2 = parse_gro(args.file2)
    except ValueError as e:
        print(f"\nFAILED: {e}\n")
        sys.exit(1)
    print(f"      OK — {n2} atoms confirmed, box = {box2}")

    # --- Step 2: box vector check ---
    print(f"\n[3/5] Checking box vectors match...")
    if len(box1) != len(box2) or any(abs(a - b) > args.box_tol for a, b in zip(box1, box2)):
        print(f"      WARNING: box vectors differ!")
        print(f"        {args.file1}: {box1}")
        print(f"        {args.file2}: {box2}")
        print(f"      Using box from '{args.file1}' for the merged system.")
        print(f"      >>> Fix this before proceeding if it is not intentional. <<<")
    else:
        print(f"      OK — box vectors match within {args.box_tol} nm tolerance.")

    # --- Step 3: pre-merge backbone sanity check on protein-like input ---
    print(f"\n[4/5] Pre-merge peptide-bond continuity check (cutoff = {args.peptide_cutoff} nm)...")
    pre_problems = []
    pre_problems += check_protein_backbone(atoms1, args.peptide_cutoff, args.file1)
    pre_problems += check_protein_backbone(atoms2, args.peptide_cutoff, args.file2)

    if pre_problems:
        print(f"      WARNING: {len(pre_problems)} broken peptide bond(s) found in INPUT files "
              f"(before merge even happens):")
        for p in pre_problems[:10]:
            print(f"        [{p['source']}] {p['res_c']}(C, idx {p['atnum_c']}) -> "
                  f"{p['res_n']}(N, idx {p['atnum_n']})  distance = {p['distance']:.3f} nm")
        if len(pre_problems) > 10:
            print(f"        ... and {len(pre_problems) - 10} more.")
        print(f"      >>> Your INPUT file already has structural problems — fix the source "
              f"file before merging. <<<")
    else:
        print(f"      OK — no broken peptide bonds detected in either input file.")

    # --- Step 4: write merged file ---
    total_atoms = n1 + n2
    print(f"\n[5/5] Writing merged file '{args.output}' ({total_atoms} total atoms)...")

    with open(args.output, 'w') as f:
        f.write(f"Merged system: {args.file1} + {args.file2}\n")
        f.write(f"{total_atoms:5d}\n")

        idx = 1
        written = 0
        for line in atoms1:
            resnum  = line[0:5]
            resname = line[5:10]
            atname  = line[10:15]
            rest    = line[20:]
            f.write(f"{resnum}{resname}{atname}{idx:5d}{rest}")
            idx += 1
            written += 1

        for line in atoms2:
            resnum  = line[0:5]
            resname = line[5:10]
            atname  = line[10:15]
            rest    = line[20:]
            f.write(f"{resnum}{resname}{atname}{idx:5d}{rest}")
            idx += 1
            written += 1

        f.write("  " + "  ".join(f"{v:.5f}" for v in box1) + "\n")

    if written != total_atoms:
        print(f"\n  INTERNAL ERROR: wrote {written} atom lines but expected {total_atoms}. "
              f"Do not use this output file.")
        sys.exit(1)

    # --- Step 5: independent re-read verification of the output file ---
    print(f"\n[Verify] Re-reading '{args.output}' from disk to confirm integrity...")
    try:
        _, n_out, atoms_out, box_out = parse_gro(args.output)
    except ValueError as e:
        print(f"\n  VERIFICATION FAILED: {e}\n")
        sys.exit(1)

    if n_out != total_atoms:
        print(f"\n  VERIFICATION FAILED: output declares {n_out} atoms but expected {total_atoms}.\n")
        sys.exit(1)

    print(f"      OK — output file re-read successfully: {n_out} atoms, box = {box_out}")

    # --- Post-merge peptide bond check on the FULL merged output ---
    print(f"\n[Verify] Post-merge peptide-bond continuity check on merged output...")
    post_problems = check_protein_backbone(atoms_out, args.peptide_cutoff, args.output)
    if post_problems:
        print(f"      WARNING: {len(post_problems)} broken peptide bond(s) found AFTER merging:")
        for p in post_problems[:10]:
            print(f"        {p['res_c']}(C, idx {p['atnum_c']}) -> "
                  f"{p['res_n']}(N, idx {p['atnum_n']})  distance = {p['distance']:.3f} nm")
        if len(post_problems) > 10:
            print(f"        ... and {len(post_problems) - 10} more.")
        print(f"      >>> The merge itself introduced these breaks — do NOT proceed to EM "
              f"with this file. <<<")
    else:
        print(f"      OK — merged protein backbone is fully continuous, no broken peptide bonds.")

    print("\n" + "=" * 70)
    if not pre_problems and not post_problems and n_out == total_atoms:
        print("  RESULT: Merge completed and fully verified. Safe to proceed to EM.")
    else:
        print("  RESULT: Problems detected — review warnings above before running EM.")
    print("=" * 70 + "\n")


if __name__ == '__main__':
    main()
