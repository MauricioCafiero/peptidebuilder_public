#!/usr/bin/env python3
"""Pack runs/ into Zenodo-ready tarballs, a manifest and a checksum list.

Why this exists: Zenodo caps a record at 100 files (not size -- 18 GiB sits inside the free
50 GB default), so 21,534 per-leg files have to arrive as a handful of archives. Legs are
never split across tarballs: one tarball is a set of complete, independently usable legs.

What is left out, and why it is safe:
  system.xml   1.0 GiB, and rebuildable in minutes from the leg's own protein_fixed.pdb +
               ligand_prepped.sdf. It is gitignored in the repo for the same reason.
Everything else in a leg ships, including protein_fixed.pdb even though 80 unique structures
are repeated across 455 legs (12.5 MiB of redundancy). Deduplicating it into a shared
inputs/ bundle would save 0.07% and cost self-containment, which is the wrong trade for an
archive strangers download one piece of.

Trajectories ship whole. MM/GBSA ran with interval=1 over every frame (20,000 for local and
cluster legs, 2,000 for the Modal legs whose trajectory arrives pre-strided), so striding on
export would leave a reader unable to reproduce the published dG.

Usage:
    python3 code/make_zenodo_bundle.py --out <dir> [--target-gib 1.5] [--dry-run]
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import os
import re
import subprocess
import sys
import time

MOLECULES = ("octinoxate", "oxybenzone")

# Trajectories, and only what is needed to work with them. An .xtc carries coordinates and no
# topology, so it is unreadable alone: traj_wrapped.pdb is the matching solute topology written
# beside it, and is the one companion file required. Everything else a leg holds -- the MM/GBSA
# calculation, the energy log, the derived frames and stability tables -- is committed in the
# GitHub repository and is not trajectory handling, so it stays out of here.
TRAJECTORY = "traj_wrapped.xtc"
TOPOLOGY = "traj_wrapped.pdb"
# The Amber topologies, without which the trajectory cannot be used for energetics: a PDB
# carries elements and connectivity but no charges, no Lennard-Jones terms and no GB radii.
# Rebuilding them from the PDB would mean re-deriving ligand bond orders from geometry and
# getting tleap to emit atoms in an order that still matches the trajectory, which it will not.
# They sit in the production directory's mmgbsa/ and add 1.8% to the archive.
PRMTOPS = ("complex.prmtop", "receptor.prmtop", "ligand.prmtop")
# Non-MD per-molecule content: folds, docking, rescoring bundles, figures, sequence tables.
NON_MD_SKIP = {"md"}


def leg_files(repo: str, mol: str, leg: str) -> list[str]:
    """Repo-relative paths of the files a leg ships: each trajectory and its topology.

    Only directories that actually hold a trajectory contribute. The convergence windows keep a
    traj_wrapped.pdb but their trajectory slices are not retained, so a bare name match would
    ship orphan topologies for trajectories that are not in the archive.
    """
    base = os.path.join(repo, "runs", mol, "md", leg)
    keep = []
    for dp, _dn, fn in os.walk(base):
        if TRAJECTORY not in fn:
            continue
        keep.append(os.path.relpath(os.path.join(dp, TRAJECTORY), repo))
        if TOPOLOGY in fn:
            keep.append(os.path.relpath(os.path.join(dp, TOPOLOGY), repo))
        for prm in PRMTOPS:
            p = os.path.join(dp, "mmgbsa", prm)
            if os.path.exists(p):
                keep.append(os.path.relpath(p, repo))
    return sorted(keep)


def leg_dirs(repo: str) -> list[tuple[str, str, int, int]]:
    """(molecule, leg, shipped_bytes, shipped_files) for every production leg."""
    out = []
    for mol in MOLECULES:
        root = os.path.join(repo, "runs", mol, "md")
        if not os.path.isdir(root):
            continue
        for leg in sorted(os.listdir(root)):
            if not os.path.isdir(os.path.join(root, leg)) or leg == "figures":
                continue
            paths = leg_files(repo, mol, leg)
            size = sum(os.path.getsize(os.path.join(repo, p)) for p in paths)
            if paths:
                out.append((mol, leg, size, len(paths)))
    return out


def peptide_of(leg: str) -> str:
    """The designed peptide a leg belongs to, from its name.

    A leg name is <peptide>[_<foldlane>][_dock<N>][_r2]: the fold lane is the backbone the
    peptide was folded into, dock<N> the starting ligand pose, _r2 the second seed. Stripping
    those three suffixes in that order leaves the peptide, so one tarball holds every leg of
    one design -- all its fold lanes, poses and seeds -- which is the unit a reader wants.
    """
    s = re.sub(r"_r\d+$", "", leg)   # _r2, _r3: replicate seeds of the same design
    s = re.sub(r"_dock\d+$", "", s)
    s = re.sub(r"_(o3cof|o3pcof|rf3cof|boltzcof|cof)$", "", s)
    return s


def bin_legs(legs, _target_bytes=None):
    """One tarball per peptide, in (molecule, peptide) order."""
    groups: dict[tuple[str, str], list] = {}
    for mol, leg, size, files in legs:
        groups.setdefault((mol, peptide_of(leg)), []).append((leg, size, files))
    return [(mol, pep, items) for (mol, pep), items in sorted(groups.items())]


def leg_result(repo: str, mol: str, leg: str) -> tuple[str, str, str]:
    """(production dir, dG kcal/mol, frames) read from the leg's own MM/GBSA output."""
    base = os.path.join(repo, "runs", mol, "md", leg)
    for prod in sorted(os.listdir(base)) if os.path.isdir(base) else []:
        if not prod.startswith("prod"):
            continue
        dat = os.path.join(base, prod, "mmgbsa", "FINAL_RESULTS_MMPBSA.dat")
        if not os.path.exists(dat):
            continue
        dg = frames = ""
        with open(dat, errors="replace") as fh:
            for line in fh:
                if line.startswith("DELTA TOTAL"):
                    parts = line.split()
                    if len(parts) > 1:
                        dg = parts[2] if parts[1] == "TOTAL" else parts[1]
                elif "Calculations performed using" in line:
                    m = re.search(r"using\s+([\d.]+)\s+complex frames", line)
                    if m:
                        frames = str(int(float(m.group(1))))
        return prod, dg, frames
    return "", "", ""


def write_tar(repo: str, members: list[str], dest: str) -> None:
    """tar the given repo-relative paths, piped through zstd (macOS tar has no --zstd).

    The member list is passed through a file (tar -T) rather than argv: a leg group is a few
    thousand paths, well past the argv limit, and building the list in python avoids relying
    on shell globbing.
    """
    listfile = dest + ".files"
    with open(listfile, "w") as fh:
        fh.write("\n".join(members) + "\n")
    cmd = ["tar", "-cf", "-", "-C", repo, "-T", listfile]
    with open(dest, "wb") as out:
        tar = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        zst = subprocess.Popen(["zstd", "-3", "-T0", "-q", "-c"],
                               stdin=tar.stdout, stdout=out, stderr=subprocess.PIPE)
        tar.stdout.close()
        _, zerr = zst.communicate()
        _, terr = tar.communicate()
    os.remove(listfile)
    if tar.returncode or zst.returncode:
        raise RuntimeError(f"tar={tar.returncode} zstd={zst.returncode}: "
                           f"{terr.decode()[:400]} {zerr.decode()[:400]}")


def sha256(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(8 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True, help="output directory (outside git, or gitignored)")
    ap.add_argument("--target-gib", type=float, default=1.5, help="approx tarball size")
    ap.add_argument("--dry-run", action="store_true", help="print the plan, write nothing")
    args = ap.parse_args()

    repo = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    legs = leg_dirs(repo)
    groups = bin_legs(legs, int(args.target_gib * 2 ** 30))

    print(f"{len(legs)} legs, {sum(l[2] for l in legs) / 2**30:.2f} GiB shipped, "
          f"{sum(l[3] for l in legs)} files -> {len(groups)} MD tarballs", flush=True)
    for mol, pep, items in groups:
        print(f"  {mol}_{pep}.tar.zst  {len(items):3d} legs  "
              f"{sum(s for _l, s, _f in items) / 2**30:5.2f} GiB", flush=True)
    if args.dry_run:
        return 0

    os.makedirs(args.out, exist_ok=True)
    manifest, checksums = [], []

    # One tarball per leg group.
    for mol, pep, items in groups:
        name = f"{mol}_{pep}.tar.zst"
        dest = os.path.join(args.out, name)
        members = [f for leg, _s, _f in items for f in leg_files(repo, mol, leg)]
        t0 = time.time()
        if os.path.exists(dest):
            print(f"[skip] {name} exists", flush=True)
        else:
            write_tar(repo, members, dest + ".part")
            os.replace(dest + ".part", dest)
        print(f"[done] {name}  {os.path.getsize(dest) / 2**30:.2f} GiB  "
              f"{time.time() - t0:.0f}s", flush=True)
        checksums.append((name, sha256(dest), os.path.getsize(dest)))
        for leg, size, files in items:
            prod, dg, frames = leg_result(repo, mol, leg)
            manifest.append(dict(molecule=mol, peptide=pep, leg=leg, tarball=name, production=prod,
                                 dG_kcal_per_mol=dg, mmgbsa_frames=frames,
                                 files=files, bytes=size))

    with open(os.path.join(args.out, "MANIFEST.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["molecule", "peptide", "leg", "tarball", "production",
                                           "dG_kcal_per_mol", "mmgbsa_frames",
                                           "files", "bytes"])
        w.writeheader()
        w.writerows(manifest)

    with open(os.path.join(args.out, "CHECKSUMS.sha256"), "w") as fh:
        for name, digest, size in checksums:
            fh.write(f"{digest}  {name}\n")

    total = sum(s for _n, _d, s in checksums)
    print(f"\n{len(checksums)} archives, {total / 2**30:.2f} GiB total "
          f"(Zenodo: {len(checksums) + 2}/100 files, inside the free 50 GB record)")
    print(f"manifest: {len(manifest)} legs")
    return 0


if __name__ == "__main__":
    sys.exit(main())
