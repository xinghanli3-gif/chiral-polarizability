# chiral-polarizability

Optical polarizability of biomolecules from their PDB structures, computed with full-wave FDTD (Tidy3D). So far this covers the **electric polarizability tensor** of:

* **BSA**, a protein, benchmarked against the atomistic result of Booth *et al.* (2022);
* **yeast tRNA<sup>Phe</sup>**, an RNA.

The next steps are DNA, and the magneto-electric response $`\alpha_{em}`$. A [section below](#extension-magneto-electric-polarizability-and-its-limitation) describes how $`\alpha_{em}`$ would be computed with this method, and why the electronic response of real molecules lies outside it.

<p align="center"><img src="figures/bsa_polarizability.png" width="900"></p>

*Left: the sphere model of BSA, with the principal axes of the computed polarizability tensor in red. Right: diagonal elements and orientation average compared with Booth et al. (the vertical axis starts at 5000 Å³).*

## Method

1. **Structure.** The heavy atoms of the selected chain(s) are read from the PDB file, which is downloaded from RCSB if it is not present. With `--hetatm`, HETATM residues such as modified nucleotides are also read. Water and single-atom ions are always excluded.
2. **Sphere model.** Each atom becomes a dielectric sphere of radius $`r = 2.0`$ Å. The refractive index is $`n = 1.60`$ for proteins and $`n = 1.66`$ for RNA (see below).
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

### tRNA<sup>Phe</sup> (PDB 1EHZ, chain A, 1652 heavy atoms)

<p align="center"><img src="figures/trna_polarizability.png" width="900"></p>

The model includes the 14 modified nucleotides (323 atoms; `--hetatm`). The Mg²⁺/Mn²⁺ ions and water molecules are excluded.

**Refractive index.** RNA is denser than protein, so the protein value $`n = 1.60`$ does not apply. The value is obtained by inverting the Wiener relation for dilute solutions,

```math
\frac{\mathrm dn}{\mathrm dc} = \frac32\,\bar v\, n_0\, \frac{n^2 - n_0^2}{n^2 + 2n_0^2},
```

with $`\mathrm dn/\mathrm dc = 0.172`$ mL/g (the value used for mRNA in SEC-MALS) and a partial specific volume $`\bar v \approx 0.55`$ mL/g (reported RNA values range from 0.46 to 0.58 mL/g). This gives $`n = 1.66`$. Over $`\bar v = 0.50`$–$`0.58`$ mL/g the inferred index runs from 1.70 to 1.65, which changes $`\alpha`$ by about 5 %.

Polarizability tensor (Å³, vacuum):

| | x | y | z |
|---|---|---|---|
| **x** | 2036.8 | 90.2 | −98.5 |
| **y** | 90.2 | 2252.8 | 116.5 |
| **z** | −98.5 | 116.5 | 2409.2 |

$`\bar\alpha = 2232.9`$ Å³. The eigenvalues are 1963.2, 2259.2 and 2476.4 Å³.

There is no published reference value for this molecule, so this result is not benchmarked.

### Protein vs. RNA

| | BSA | tRNA<sup>Phe</sup> |
|---|---|---|
| mass | 66.4 kDa | ≈ 24.9 kDa |
| $`\bar\alpha`$ | 5764 Å³ | 2233 Å³ |
| $`\bar\alpha`$ per mass | 86.8 Å³/kDa | 89.7 Å³/kDa |
| eigenvalue ratio max/min | 1.06 | **1.26** |
| rms extent along principal axes | 10.5 / 16.1 / 17.7 Å | 5.6 / 11.4 / 19.2 Å |
| $`\bar\alpha`$ relative to an equal-volume sphere | +4.9 % | +6.5 % |

* **Anisotropy follows shape.** The L-shaped tRNA is about four times as anisotropic as the nearly globular BSA. Its polarizability axes coincide with the geometric principal axes, with $`\lvert\cos\rvert = 0.96`$–$`0.98`$. The largest eigenvalue lies along the longest dimension and the smallest along the thinnest. This is the depolarization effect: an elongated body depolarizes least along its long axis.
* **Polarizability per mass is almost the same.** RNA's higher refractive index is largely offset by its higher density. This matches the similar refractive index increments of nucleic acids and proteins (0.17 vs. 0.185 mL/g).

### Notes

* **Sensitivity to the model parameters.** In a homogeneous-body model, $`\alpha`$ scales roughly with the occupied volume, which depends strongly on the sphere radius. For BSA, a 0.1 Å change in $`r`$ moves $`\bar\alpha`$ by roughly 7 %. The close agreement with Booth *et al.* at $`r = 2.0`$ Å and $`n = 1.60`$ should be read with this in mind. A radius scan is the natural next check.
* **Shape.** $`\bar\alpha`$ exceeds the Clausius–Mossotti value of a sphere with the same volume. For a non-spherical body, the depolarization factors still sum to one, but the average response increases. This is what the full-wave calculation adds over a volume-only estimate.
* **Relation to experiment.** Optical measurements give the *excess* polarizability in water. For BSA, Vollmer *et al.* report about 3850 Å³, which Booth *et al.* convert to about 7800 Å³ molecular. The calculations here fall below that.

## Extension: magneto-electric polarizability and its limitation

The same setup can also give the **electric–magnetic cross polarizability** $`\alpha_{em}`$, which is the quantity behind optical activity and circular dichroism. To first order in the molecular size, a chiral molecule responds as

```math
\mathbf p = \alpha_{ee}\,\mathbf E + \alpha_{em}\,\mathbf H, \qquad
\mathbf m = \alpha_{me}\,\mathbf E + \alpha_{mm}\,\mathbf H ,
```

and the isotropic part of $`\alpha_{em}`$ (the Rosenfeld tensor $`G'`$) changes sign between enantiomers.

**How it would be computed here.**

* *Excitation.* Shift the two counter-propagating plane waves by half a period, so that the molecule sits at the **magnetic antinode / electric node** of the standing wave. The induced electric dipole is then driven by $`\mathbf H`$ alone, which gives $`\alpha_{em} = p / H_0`$. Alternatively, keep the electric antinode and extract the induced magnetic dipole, $`\mathbf m = \tfrac12\int \mathbf r \times \mathbf J\, \mathrm dV`$, from the **induced polarization current only**, $`\mathbf J = -i\omega\varepsilon_0(\varepsilon - \varepsilon_m)\mathbf E`$. Using the total $`\nabla\times\mathbf H`$ instead would add the displacement current of the background and incident field, and the result would then depend on the integration box.
* *Bookkeeping.* Keep the complex value and its sign; taking the absolute value discards the handedness. Repeat for three orientations and average the trace.
* *Built-in checks.* An achiral body such as a sphere must give $`\alpha_{em} = 0`$. The mirror image of the structure (for example $`x \to -x`$ applied to all atoms) must give $`\alpha_{em}`$ of equal magnitude and opposite sign.

**Limitation: this captures structural (form) chirality, not electronic chirality.** In the sphere model every atom is an isotropic, achiral dielectric. Any $`\alpha_{em}`$ it produces comes **only from the chiral arrangement of the material**, the geometry of the helix or fold. For an object of size $`a`$ this effect is first order in the retardation parameter, roughly $`\alpha_{em}/\alpha_{ee} \sim k a \times`$ (a geometric chirality factor). For a 5–10 nm biomolecule at visible wavelengths, $`ka \approx 0.05`$–$`0.1`$.

In real biomolecules, optical activity is dominated by the **electronic response**: the intrinsic chirality of electronic transitions, such as the peptide n→π\* and π→π\* transitions and the nucleobase π→π\* transitions, and the exciton coupling between neighbouring chromophores in α-helices, β-sheets and stacked bases. These transitions lie in the UV, and their rotational strengths carry the molecule's chirality directly. A homogeneous isotropic $`\varepsilon`$ contains none of this. The electronic contribution is generally much larger than the structural one, so for molecules **the $`\alpha_{em}`$ from this method should be read as the form-chirality contribution only, not as the molecule's optical activity**. It is expected to underestimate the magnitude and may not even reproduce the sign of measured optical rotation or CD.

Capturing the electronic part needs a molecular model of the response. Options include an anisotropic or chiral (bi-isotropic, Pasteur $`\kappa`$) material derived from the chromophores, a coupled-oscillator or exciton model of the transition dipoles, or quantum-chemical rotatory strengths (e.g. TDDFT). The present full-wave approach remains useful for nanostructures whose chirality is genuinely geometric, such as plasmonic or dielectric helices, and for estimating the geometric background on top of which the electronic signal sits.

## Usage

```bash
pip install -r requirements.txt          # tidy3d, numpy (Tidy3D API key configured)

python tidy3d_polarizability.py                      # build and check the 3 simulations (free)
python tidy3d_polarizability.py --run                # run them (prints the cost, asks before submitting)
python tidy3d_polarizability.py --analyze            # tensor, average, comparison -> results/

python tidy3d_polarizability.py --sphere-test --run      # validation sphere
python tidy3d_polarizability.py --sphere-test --analyze

# tRNA-Phe (same three steps: dry run, --run, --analyze)
python tidy3d_polarizability.py --pdb structures/1EHZ.pdb --hetatm --n 1.66 --run
python tidy3d_polarizability.py --pdb structures/1EHZ.pdb --hetatm --n 1.66 --analyze
```

Options: `--pdb structures/<ID>.pdb`, `--chain` (one or several, e.g. `A,B` for a duplex), `--hetatm`, `--radius` (Å), `--n`, `--medium {vacuum,water}`, `--dl` (grid step in Å, default 1.0). Raw simulation data go to `data/` and are not tracked.

## References

* L. S. Booth *et al.*, *Modelling of the dynamic polarizability of macromolecules for single-molecule optical biosensing*, Sci. Rep. **12**, 1995 (2022). doi:[10.1038/s41598-022-05586-0](https://doi.org/10.1038/s41598-022-05586-0)
* RNA refractive index increment: dn/dc = 0.172 mL/g for mRNA, Agilent application note 5994-7745EN (SEC-MALS).
* RNA partial specific volume: reported range 0.46–0.58 mL/g, see e.g. the pRNA study in *Comput. Math. Methods Med.* **6**(2) and references therein.
* H. Shi, P. B. Moore, *The crystal structure of yeast phenylalanine tRNA at 1.93 Å resolution*, RNA **6**, 1091 (2000) (PDB 1EHZ).
