# Inertial drag and flow deflection in rotated and graded porous lattices

[![arXiv](https://img.shields.io/badge/arXiv-2612.42999-b31b1b.svg)](https://arxiv.org/abs/2612.42999)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25660835.svg)](https://doi.org/10.5281/zenodo.25660835)
[![Hugging Face](https://img.shields.io/badge/Hugging%20Face-dataset-ffcc4d.svg)](https://huggingface.co/datasets/m-jadidi/tpms-rotated-graded-lattices)
[![Code: MIT](https://img.shields.io/badge/code-MIT-blue.svg)](LICENSE)
[![Data: CC BY 4.0](https://img.shields.io/badge/data-CC%20BY%204.0-lightgrey.svg)](LICENSE-DATA.txt)

Data, drag model and code of the paper

> M. Jadidi, *Inertial drag and flow deflection in rotated and graded porous lattices*, [arXiv:2612.42999](https://arxiv.org/abs/2612.42999) (2026).

Porous lattices are usually designed with drag laws measured in uniform samples along one axis. This repository provides
2564 pore-resolved simulations of six triply periodic minimal surface (TPMS) networks that show when these laws still hold
once the lattice is rotated or its porosity is graded. A short script predicts the drag and the direction of the flow for new cases.

![The six networks, the rotation of the lattice and the grading of the porosity](docs/figure_1.png)

*Figure 1 of the paper. The six networks, the rotation of the lattice in a fixed force, and the grading of the porosity.*

## What you can do with it

- **Predict** the permeability, the drag and the flow deflection of a rotated or graded Gyroid, Diamond, Fischer-Koch S, Primitive, I-WP or Neovius lattice.
- **Generate** the voxel geometry of every lattice of the study, or of your own rotated and graded lattices.
- **Compare** your simulations, experiments or drag laws with 2564 runs from creeping flow to a cell Reynolds number of 1000.

## Quick start

Python 3.8 or later is needed. The prediction script uses numpy only.

```bash
git clone https://github.com/jadidicfd/tpms-rotated-graded-lattices.git
cd tpms-rotated-graded-lattices
pip install -r requirements.txt

# Primitive lattice of porosity 0.65, force along the cell axis and at 45 degrees to it, Re = 100
python code/predict_lattice.py rotated P 0.65 --theta 0 --Re 100
python code/predict_lattice.py rotated P 0.65 --theta 45 --Re 100

# Gyroid graded from porosity 0.15 to 0.95, gradient at 45 degrees to the force
python code/predict_lattice.py graded G 0.15 0.95 --phi 45 --Re 100

# voxel geometry of a graded Gyroid as a boolean array, True in the solid
python code/make_lattice.py gdir_G_p45_up --N 48 --out gyroid.npy

# the numbers of the abstract, recomputed from the tables
python examples/reproduce_abstract_numbers.py
```

The first two commands give friction factors of 1.77 and 4.19, so rotation raises the drag of this lattice 2.4 times. The third
gives a flow deflection of 29.0 degrees, and the simulation of the same lattice gives 28.7 degrees.

The definitions are `Re = U L / nu`, `f = G L / U^2` and `R = G K / (nu U)`. Here `L` is the edge of the cubic cell, `U` the superficial
velocity, `G` the force per unit mass and `K` the permeability. The letters of the networks are G Gyroid, D Diamond, S Fischer-Koch S, P Primitive, I I-WP and V Neovius.

## Main findings

- At weak inertia, the drag along a cell axis and along a face diagonal determines both the drag and the flow deflection in every other direction.
- The low axial drag of the Primitive and I-WP networks is associated with kinetic energy that is carried from one constriction to the next. Rotation by 45 degrees shortens this carry-over from 3.6 to 1.4 cells in the Primitive and from 2.7 to 0.7 cells in the I-WP (Re = 300, porosity 0.65).
- Two criteria tell when a graded lattice behaves as a stack of uniform layers. In 213 simulations with streamwise gradients the median drag error of the layered-medium model is 3 % when both are met and 22 % otherwise.
- Oblique porosity gradients deflect the flow by up to 44 degrees. The model predicts this deflection with a median error of less than 1 degree.

![Drag of the rotated lattices divided by the drag along a cell axis](docs/figure_4_rotation.png)

*Figure 4 of the paper. Drag of rotated lattices of porosity 0.65 divided by the drag along a cell axis, against the angle of the force. Colours give the Reynolds number.*

## Contents

| folder | content |
|---|---|
| `code/predict_lattice.py` | prediction of drag and deflection |
| `code/make_lattice.py`, `lattices.json`, `p2_geom.py`, `tpms_geom.py` | voxel geometry of every lattice, from its specification |
| `code/creeping_flow.py`, `line_of_sight.py` | solver of the creeping-flow problems and share of the pore space with a straight path |
| `data/runs.csv` | the 2564 simulations, with geometry, direction, drag, mean flow and numerical quality |
| `data/*.csv` | permeability and inertial coefficients, weak-inertia constants, carry-over lengths, numerical checks and errors of published laws |
| `data/figures/` | the numbers behind each figure of the paper and its supplementary material |
| `data/README_tables.txt` | every column, unit and flag |
| `model/` | drag model of the uniform lattices, read by `predict_lattice.py` |

Runs that do not enter the results of the paper are marked `no` in the column `used` of `runs.csv`, with the reason in `remark`.

## Range and limits

- The predictions cover the porosity range of each network shown in figure 1 and Reynolds numbers up to 1000. The script stops with a message outside this range.
- The layered-medium model underestimates the drag of the Primitive several times for a steep streamwise gradient.
- The simulations describe periodic lattices. Side walls and samples of only a few cells are not included.
- The lattice-Boltzmann solver and the flow fields are not part of this repository. The fields of the runs shown in the figures are available from the author on request.

## Citation

Please cite the paper, and the Zenodo record if you use the data or the code.

```bibtex
@misc{Jadidi2026lattices,
  author        = {Jadidi, Mohammad},
  title         = {Inertial drag and flow deflection in rotated and graded porous lattices},
  year          = {2026},
  eprint        = {2612.42999},
  archivePrefix = {arXiv},
  primaryClass  = {physics.flu-dyn},
  doi           = {10.48550/arXiv.2612.42999},
  url           = {https://arxiv.org/abs/2612.42999}
}

@misc{Jadidi2026latticesdata,
  author    = {Jadidi, Mohammad},
  title     = {Inertial drag and flow deflection in rotated and graded porous lattices: data and code},
  year      = {2026},
  publisher = {Zenodo},
  version   = {1.0.0},
  doi       = {10.5281/zenodo.25660835},
  url       = {https://doi.org/10.5281/zenodo.25660835}
}
```

## Licence

The code (folders `code` and `examples`) is under the [MIT licence](LICENSE). The data, the model and the figures (folders `data`, `model` and `docs`) are under
[CC BY 4.0](LICENSE-DATA.txt). The folders `code`, `data` and `model` are identical to version 1.0.0 of the [Zenodo record](https://doi.org/10.5281/zenodo.25660835).
The tables can also be browsed on [Hugging Face](https://huggingface.co/datasets/m-jadidi/tpms-rotated-graded-lattices).

## Contact

Mohammad Jadidi, University of Bristol, [ORCID 0000-0001-5104-1505](https://orcid.org/0000-0001-5104-1505). Questions and comparisons with other data are welcome as [issues](https://github.com/jadidicfd/tpms-rotated-graded-lattices/issues).
