"""make_lattice.py - voxel geometry of every lattice of the paper, and of new ones. Needs numpy (scipy only for the check of the connection of the phases).

  python make_lattice.py gdir_G_p45_up                      builds the lattice of the runs gdir_G_p45_up_Re* (names in data/runs.csv)
  python make_lattice.py gdir_G_p45_up --N 48 --out g.npy   the same on a coarser grid, written as a boolean array, True in the solid

In Python, p2_geom.build(spec) returns the solid mask, a dictionary with the porosity of the box and the periods of the box.
A specification has the family A, the grid nodes per cell edge N, the cells of the box and the porosity eps. Graded lattices add
  kind   cos or saw   sinusoidal or asymmetric sawtooth profile along the box axis gax with a period of P cells
         cosv or sawv the same along the vector k, in cycles per cell, so that k = [0.2, 0, 0.2] is a gradient at 45 degrees
  de     half the range of the porosity
The force of the run points along dir. lattices.json holds the specification of every lattice, by the name of the run without _Re."""
import argparse
import json
from pathlib import Path

import numpy as np

import p2_geom

LATTICES = Path(__file__).resolve().parent / "lattices.json"


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("name")
    p.add_argument("--N", type=int, help="nodes per cell edge, default as in the paper")
    p.add_argument("--out", help="file for the boolean array")
    q = p.parse_args()
    spec = json.loads(LATTICES.read_text()).get(q.name)
    if spec is None:
        p.error("unknown lattice, see the run names in data/runs.csv")
    if q.N:
        spec["N"] = q.N
    solid, info, _ = p2_geom.build(spec)
    print(json.dumps(spec))
    print(f"box {solid.shape}, porosity {info['eps_box']:.5f}")
    if q.out:
        np.save(q.out, solid)


if __name__ == "__main__":
    main()
