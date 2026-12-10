"""
Electric polarizability tensor of a biomolecule from its PDB file with Tidy3D.
Default: BSA (PDB 3V03, chain A), compared with Booth et al., Sci. Rep. 12, 1995
(2022), alpha_avg = 5860 A^3.

Steps
-----
1. Read the heavy atoms of one chain from the PDB file (downloaded from RCSB
   if structures/<ID>.pdb is missing).
2. Sphere model: one dielectric sphere (radius R_ATOM, index N_PROTEIN) per atom.
3. Two counter-propagating plane waves with the same polarization -> standing
   wave whose E antinode (H node) is at the protein: pure electric excitation.
4. Induced dipole  p = eps0 * Int (eps(r) - eps_m) E(r) dV  over the protein box
   (the integrand is zero outside the protein, so the box size does not matter).
   Incident field E0 is read in the same simulation, at a point far from the protein.
5. alpha[:, k] = p / E0_k for E along k = x, y, z  ->  alpha_avg = trace / 3.
   Reported as a polarizability volume in A^3: alpha / (4 pi eps0) / 1e-30.

Booth's 5860 A^3 is the polarizability of the molecule itself (no solvent), so
the default background is vacuum. Use --medium water for the value in water.

Usage (in the Tidy3D environment)
---------------------------------
    python tidy3d_polarizability.py                     # build, check, print estimate; no cost
    python tidy3d_polarizability.py --run               # run the 3 simulations (asks before spending credits)
    python tidy3d_polarizability.py --analyze           # alpha from data/*.hdf5, compare with Booth
    python tidy3d_polarizability.py --sphere-test --run # validate on a 2 nm sphere vs. Clausius-Mossotti

Options: --pdb structures/3V03.pdb --chain A[,B] --hetatm --radius 2.0 --n 1.60 --medium vacuum --dl 1.0
"""

import argparse
import json
import os

import numpy as np
import tidy3d as td

BOOTH_BSA = 5860.0          # A^3, Booth et al. 2022 (BSA, 3V03)
WAVELENGTH = 0.5893         # um (Booth's atomic polarizabilities are at 589.3 nm)
F0 = td.C_0 / WAVELENGTH
EPS0 = 8.8541878128e-12
ANG = 1e-4                  # 1 Angstrom in um
PERIOD = 0.060              # transverse period of the cell (um)
LENGTH = 0.060              # length along propagation, without PML (um)
# field direction -> (propagation axis, pol_angle); Tidy3D: prop z, 0 -> Ex, pi/2 -> Ey;
# prop x, 0 -> Ey, pi/2 -> Ez
POLS = {"x": ("z", 0.0), "y": ("z", np.pi / 2), "z": ("x", np.pi / 2)}


# ------------------------------------------------------------------ 1. PDB
def fetch_pdb(path):
    """Download structures/<ID>.pdb from RCSB if it is not there yet."""
    if os.path.exists(path):
        return
    import urllib.request
    pdb_id = os.path.splitext(os.path.basename(path))[0]
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    url = f"https://files.rcsb.org/download/{pdb_id}.pdb"
    print(f"downloading {url}")
    urllib.request.urlretrieve(url, path)


WATER_IONS = {"HOH", "WAT", "DOD", "H2O"}


def read_heavy_atoms(path, chains, hetatm=False):
    """
    Heavy-atom coordinates (A) of the given chains (e.g. ["A"] or ["A", "B"]); first altloc.
    ATOM records only, unless hetatm=True: then HETATM residues are included too
    (e.g. modified nucleotides in tRNA), except water and single-atom ions.
    """
    fetch_pdb(path)
    atoms, het = [], {}
    for line in open(path):
        rec = line[:6].strip()
        if rec not in ("ATOM", "HETATM") or line[21] not in chains:
            continue
        if line[16] not in (" ", "A"):
            continue
        element = line[76:78].strip() or line[12:16].strip()[0]
        if element in ("H", "D"):
            continue
        xyz = [float(line[30:38]), float(line[38:46]), float(line[46:54])]
        if rec == "ATOM":
            atoms.append(xyz)
        elif hetatm:
            resname = line[17:20].strip()
            if resname in WATER_IONS:
                continue
            het.setdefault((line[21], line[22:27], resname), []).append(xyz)
    n_het = 0
    for key, xyzs in het.items():
        if len(xyzs) > 1:                      # skip single-atom ions (Mg2+, Na+, ...)
            atoms.extend(xyzs)
            n_het += 1
    if not atoms:
        raise ValueError(f"no atoms found for chains {chains} in {path}")
    if hetatm:
        print(f"included {n_het} HETATM residues (water and single-atom ions excluded)")
    xyz = np.array(atoms)
    return xyz - xyz.mean(axis=0)            # centre the molecule at the origin


# ------------------------------------------------------------------ 2. model
def protein_structure(xyz, radius, n_protein):
    spheres = [td.Sphere(center=tuple(p * ANG), radius=radius * ANG) for p in xyz]
    return td.Structure(geometry=td.GeometryGroup(geometries=spheres),
                        medium=td.Medium(permittivity=n_protein ** 2))


def sphere_structure(radius_nm, n_protein):
    return td.Structure(geometry=td.Sphere(center=(0, 0, 0), radius=radius_nm * 1e-3),
                        medium=td.Medium(permittivity=n_protein ** 2))


# ------------------------------------------------------------------ 3. simulation
def make_sim(structure, half_size, n_medium, pol, dl):
    prop, angle = POLS[pol]
    ax = "xyz".index(prop)
    size = [PERIOD] * 3
    size[ax] = LENGTH

    pulse = td.GaussianPulse(freq0=F0, fwidth=F0 / 3)
    sources = []
    for sign, direction in ((-1, "+"), (+1, "-")):      # two counter-propagating waves
        c = [0.0, 0.0, 0.0]
        c[ax] = sign * 0.4 * LENGTH
        s = [td.inf] * 3
        s[ax] = 0
        sources.append(td.PlaneWave(center=tuple(c), size=tuple(s), direction=direction,
                                    pol_angle=angle, source_time=pulse))

    box = tuple((2 * h + 4 * dl) * ANG for h in half_size)      # half_size, dl in A
    probe = [0.45 * PERIOD] * 3                         # between periodic images, same plane
    probe[ax] = 0.0
    monitors = [
        td.FieldMonitor(name="field", center=(0, 0, 0), size=box, freqs=[F0],
                        fields=["Ex", "Ey", "Ez"], colocate=False),
        td.PermittivityMonitor(name="eps", center=(0, 0, 0), size=box, freqs=[F0]),
        td.FieldMonitor(name="incident", center=tuple(probe), size=(0, 0, 0), freqs=[F0],
                        fields=["Ex", "Ey", "Ez"]),
    ]
    edges = {d: td.Boundary.periodic() for d in "xyz"}
    edges[prop] = td.Boundary.pml()
    return td.Simulation(
        size=tuple(size),
        medium=td.Medium(permittivity=n_medium ** 2),
        structures=[structure],
        sources=sources,
        monitors=monitors,
        grid_spec=td.GridSpec.auto(
            min_steps_per_wvl=30, wavelength=WAVELENGTH,
            override_structures=[td.MeshOverrideStructure(
                geometry=td.Box(center=(0, 0, 0), size=box), dl=(dl * ANG,) * 3)]),
        boundary_spec=td.BoundarySpec(**edges),
        run_time=20 / F0,
    )


def build(args):
    n_medium = {"vacuum": 1.0, "water": 1.333}[args.medium]
    if args.sphere_test:
        structure = sphere_structure(2.0, args.n)
        half = (20.0, 20.0, 20.0)
        tag = f"sphere_{args.medium}"
        info = dict(kind="sphere", radius_A=20.0)
    else:
        chains = args.chain.split(",")
        xyz = read_heavy_atoms(args.pdb, chains, args.hetatm)
        structure = protein_structure(xyz, args.radius, args.n)
        half = tuple(np.abs(xyz).max(axis=0) + args.radius)
        pdb_id = os.path.splitext(os.path.basename(args.pdb))[0]
        tag = f"{pdb_id}_{''.join(chains)}_{args.medium}"
        info = dict(kind="molecule", atoms=len(xyz), pdb=args.pdb, chain=args.chain,
                    hetatm=args.hetatm)
        print(f"{len(xyz)} heavy atoms in chain(s) {args.chain}; "
              f"protein box {2 * np.array(half)} A")
    info.update(n_medium=n_medium, n=args.n, radius=args.radius, dl=args.dl, medium=args.medium)
    pols = ["x"] if args.sphere_test else list(POLS)
    sims = {f"{tag}_{p}": make_sim(structure, half, n_medium, p, args.dl) for p in pols}
    return sims, info, tag


# ------------------------------------------------------------------ 4./5. analysis
def dipole_moment(sd, n_medium):
    """p (C m) = eps0 * Int (eps_kk - eps_m) E_k dV, each component on its Yee grid."""
    p = np.zeros(3, complex)
    for k, c in enumerate("xyz"):
        E = getattr(sd["field"], f"E{c}").isel(f=0)
        eps = getattr(sd["eps"], f"eps_{c}{c}").isel(f=0)
        eps = eps.interp_like(E, method="nearest")
        integrand = (eps - n_medium ** 2) * E
        p[k] = EPS0 * complex(integrand.integrate(coord=["x", "y", "z"]).values) * 1e-18
    return p


def analyze(tag, info):
    cols = {}
    for pol in POLS:
        path = f"data/{tag}_{pol}.hdf5"
        if not os.path.exists(path):
            continue
        sd = td.SimulationData.from_file(path)
        e0 = np.array([complex(getattr(sd["incident"], f"E{c}").values.ravel()[0]) for c in "xyz"])
        k = "xyz".index(pol)
        if abs(e0[k]) < 0.95 * np.linalg.norm(e0):
            raise RuntimeError(f"{path}: incident field not along {pol}: {e0}")
        p = dipole_moment(sd, info["n_medium"])
        cols[pol] = (p / e0[k]).real / (4 * np.pi * EPS0) / 1e-30           # A^3
        print(f"E along {pol}: |E0| = {abs(e0[k]):.3f} V/m, "
              f"alpha_{pol}{pol} = {cols[pol][k]:.1f} A^3")
    if not cols:
        print("no data found in data/ - run with --run first")
        return

    if info["kind"] == "sphere":
        em, ep, R = info["n_medium"] ** 2, info["n"] ** 2, info["radius_A"]
        exact = em * R ** 3 * (ep - em) / (ep + 2 * em)
        a = cols["x"][0]
        print(f"\nsphere: Tidy3D {a:.1f} A^3, Clausius-Mossotti {exact:.1f} A^3, "
              f"error {100 * (a / exact - 1):+.2f} %")
        os.makedirs("results", exist_ok=True)
        with open(f"results/{tag}.json", "w") as fh:
            json.dump(dict(info, alpha_xx=a, clausius_mossotti=exact,
                           error_pct=100 * (a / exact - 1)), fh, indent=2)
        print(f"saved results/{tag}.json")
        return

    alpha = np.column_stack([cols[p] for p in "xyz"])
    alpha = 0.5 * (alpha + alpha.T)
    avg = np.trace(alpha) / 3
    print("\npolarizability tensor (A^3):")
    print(np.array2string(alpha, precision=1, suppress_small=True))
    print(f"\nalpha_avg (Tidy3D, sphere model)  = {avg:8.1f} A^3")
    is_bsa = os.path.basename(info["pdb"]).upper().startswith("3V03")
    if is_bsa:
        print(f"alpha_avg (Booth et al. 2022)     = {BOOTH_BSA:8.1f} A^3")
        print(f"difference                        = {100 * (avg / BOOTH_BSA - 1):+8.2f} %")
    if is_bsa and info["medium"] != "vacuum":
        print("(note: Booth's value is for the molecule in vacuum; this run is in "
              f"{info['medium']}, so the numbers are not directly comparable)")
    os.makedirs("results", exist_ok=True)
    out = dict(info, alpha_tensor=alpha.tolist(), alpha_avg=avg,
               eigenvalues=np.linalg.eigvalsh(alpha).tolist())
    if is_bsa:
        out.update(booth=BOOTH_BSA, difference_pct=100 * (avg / BOOTH_BSA - 1))
    with open(f"results/{tag}.json", "w") as fh:
        json.dump(out, fh, indent=2)
    print(f"saved results/{tag}.json")


# ------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pdb", default="structures/3V03.pdb")
    ap.add_argument("--chain", default="A", help="chain ID(s), comma-separated, e.g. A,B")
    ap.add_argument("--hetatm", action="store_true",
                    help="also read HETATM residues (modified nucleotides), not water/ions")
    ap.add_argument("--radius", type=float, default=2.0, help="atom sphere radius (A)")
    ap.add_argument("--n", type=float, default=1.60, help="refractive index of the spheres")
    ap.add_argument("--medium", choices=["vacuum", "water"], default="vacuum")
    ap.add_argument("--dl", type=float, default=1.0, help="grid step in the protein (A)")
    ap.add_argument("--sphere-test", action="store_true")
    ap.add_argument("--run", action="store_true")
    ap.add_argument("--analyze", action="store_true")
    args = ap.parse_args()

    sims, info, tag = build(args)
    if args.analyze:
        analyze(tag, info)
        return
    for name, sim in sims.items():
        print(f"{name:24s} {sim.num_cells / 1e6:6.2f} M cells, {sim.num_time_steps} time steps")
    if not args.run:
        print("\nDry run (nothing submitted). Add --run to submit.")
        return

    from tidy3d import web
    batch = web.Batch(simulations=sims, folder_name="bsa_polarizability", verbose=True)
    cost = batch.estimate_cost()
    print(f"\nestimated cost: {cost} FlexCredits")
    if input("submit? [y/N] ").strip().lower() != "y":
        print("not submitted")
        return
    os.makedirs("data", exist_ok=True)
    results = batch.run(path_dir="data")
    for name, sd in results.items():
        sd.to_file(f"data/{name}.hdf5")
    analyze(tag, info)


if __name__ == "__main__":
    main()
