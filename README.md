# chiral-polarizability

Optical polarizability of biomolecules from their PDB structures, computed with full-wave FDTD (Tidy3D). The first step, documented here, is the **electric polarizability tensor of BSA**, benchmarked against the atomistic result of Booth *et al.* (2022). The next steps are DNA and RNA structures, and later the chiral (magneto-electric) response.

<p align="center"><img src="figures/bsa_polarizability.png" width="900"></p>

*Left: the sphere model of BSA, with the principal axes of the computed polarizability tensor in red. Right: diagonal elements and orientation average compared with Booth et al. (the vertical axis starts at 5000 Å³).*

## Method

1. **Structure.** The heavy atoms of one chain are read from the PDB file, which is downloaded from RCSB if it is not present.
2. **Sphere model.** Each atom becomes a dielectric sphere of radius $`r = 2.0`$ Å and refractive index $`n = 1.60`$.
3. **Excitation.** Two counter-propagating plane waves of equal polarization form a standing wave. Its electric antinode, where the magnetic field vanishes, sits at the molecule, so the excitation is purely electric. The wavelength is 589.3 nm, the wavelength of Booth's atomic polarizabilities. The molecule (~10 nm) is far smaller than the wavelength, so the response is quasi-static. Each run uses a 60 nm cell, periodic in the two transverse directions, with PML along the propagation axis.
4. **Induced dipole.** The dipole is the volume integral of the excess polarization,

```math
\mathbf p = \varepsilon_0 \int \big(\varepsilon(\mathbf r) - \varepsilon_m\big)\, \mathbf E(\mathbf r)\, \mathrm dV ,
```

   which vanishes outside the molecule and is therefore independent of the integration box. The incident field $`E_0`$ is read in the same simulation, at a point between periodic images.

5. **Tensor.** Three runs, with $`\mathbf E \parallel x, y, z`$, give the columns $`\alpha_{jk} = p_j / E_{0,k}`$. The orientation average is $`\bar\alpha = \operatorname{tr}\alpha / 3`$. Results are given as polarizability volumes, $`\alpha/(4\pi\varepsilon_0)`$ in Å³.

Booth's value is the polarizability of the molecule itself, without solvent, so the comparison is done in **vacuum** ($`\varepsilon_m = 1`$).

## Results

### Validation: dielectric sphere

A sphere with $`R = 2`$ nm and $`n = 1.6`$ in vacuum, compared with Clausius–Mossotti, $`\alpha = R^3(\varepsilon-1)/(\varepsilon+2)`$:

| Tidy3D | analytic | error |
|---|---|---|
| 2748.1 Å³ | 2736.8 Å³ | **+0.41 %** |

### BSA (PDB 3V03, chain A, 4376 heavy atoms)

Polarizability tensor (Å³):

| | x | y | z |
|---|---|---|---|
| **x** | 5729.0 | −34.0 | −30.5 |
| **y** | −34.0 | 5697.5 | −139.2 |
| **z** | −30.5 | −139.2 | 5864.7 |

The eigenvalues are 5602.9, 5744.4 and 5944.0 Å³. The response is nearly isotropic: the eigenvalues spread by 6 %.

| | $`\bar\alpha`$ (Å³) | difference |
|---|---|---|
| **this work** (Tidy3D, sphere model, vacuum) | **5763.7** | **−1.6 %** |
| Booth *et al.* 2022 (interacting atomic dipoles, united-atom, MD average) | 5860 | — |

Raw numbers: [`results/3V03_A_vacuum.json`](results/3V03_A_vacuum.json), [`results/sphere_vacuum.json`](results/sphere_vacuum.json).

### Notes

* **Sensitivity to the model parameters.** In a homogeneous-body model, $`\alpha`$ scales roughly with the occupied volume, which depends strongly on the sphere radius. For BSA, a 0.1 Å change in $`r`$ moves $`\bar\alpha`$ by roughly 7 %. The close agreement at $`r = 2.0`$ Å and $`n = 1.60`$ should be read with this in mind. A radius scan is the natural next check.
* **Shape.** $`\bar\alpha`$ is about 5 % larger than a Clausius–Mossotti sphere of the same volume would give. For a non-spherical body, the depolarization factors still sum to one, but the average response increases. This is what the full-wave calculation adds over a volume-only estimate.
* **Relation to experiment.** Optical measurements give the *excess* polarizability in water. For BSA, Vollmer *et al.* report about 3850 Å³, which Booth *et al.* convert to about 7800 Å³ molecular. Both calculations above fall below that.

## Usage

```bash
pip install -r requirements.txt          # tidy3d, numpy (Tidy3D API key configured)

python tidy3d_polarizability.py                      # build and check the 3 simulations (free)
python tidy3d_polarizability.py --run                # run them (prints the cost, asks before submitting)
python tidy3d_polarizability.py --analyze            # tensor, average, comparison -> results/

python tidy3d_polarizability.py --sphere-test --run      # validation sphere
python tidy3d_polarizability.py --sphere-test --analyze
```

Options: `--pdb structures/<ID>.pdb`, `--chain`, `--radius` (Å), `--n`, `--medium {vacuum,water}`, `--dl` (grid step in Å, default 1.0). Raw simulation data go to `data/` and are not tracked.

## Reference

L. S. Booth *et al.*, *Modelling of the dynamic polarizability of macromolecules for single-molecule optical biosensing*, Sci. Rep. **12**, 1995 (2022). doi:[10.1038/s41598-022-05586-0](https://doi.org/10.1038/s41598-022-05586-0)
