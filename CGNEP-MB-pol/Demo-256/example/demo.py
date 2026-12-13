"""256-bead CGNEP-MB-pol tutorial. Run with Python from any directory."""
import argparse
from pathlib import Path
import hashlib
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from ase import units
from ase.io import read
from ase.md.langevin import Langevin
from ase.md.verlet import VelocityVerlet
from ase.md.velocitydistribution import MaxwellBoltzmannDistribution, Stationary
from calorine.calculators import CPUNEP

HERE = Path(__file__).resolve().parent
POT = HERE.parent / "nep.txt"
SEED = 2026
MASS = 18.015  # u


def run(half_step=False):
    factor = 2 if half_step else 1
    dt = 5.0/factor  # fs, hold duration and sample spacing fixed
    out = HERE / ("results_half" if half_step else "results")
    atoms = read(HERE / "model.xyz", format="extxyz")
    if len(atoms) != 256 or set(atoms.symbols) != {"W"} or not atoms.pbc.all():
        raise ValueError("Use the included periodic 256-bead model.xyz")
    # W is a water label. Override the elemental mass explicitly in ASE.
    if "mass" not in atoms.arrays or not np.allclose(atoms.arrays["mass"], MASS):
        raise ValueError("The GPUMD mass column must hold water masses in u.")
    atoms.set_masses(np.full(len(atoms), MASS))
    atoms.calc = CPUNEP(str(POT))
    n = len(atoms)
    box = atoms.cell.lengths()
    if not np.allclose(atoms.cell.array, 20.2*np.eye(3)):
        raise ValueError("The RDF calculation assumes the supplied cubic cell.")
    u0 = atoms.get_potential_energy()/n
    fx = atoms.get_forces()[0, 0]
    print(f"Initial energy per bead {u0:.8f} eV, first Fx {fx:.8f} eV/Å")
    if not np.allclose([u0, fx], [-0.5366093360, 0.34099799], atol=2e-5, rtol=0):
        raise ValueError("Check the starting structure and potential version.")
    # Check the analytic x force by a central energy difference.
    x0 = atoms.positions[0, 0]
    h = 1e-4
    atoms.positions[0, 0] = x0 + h
    eplus = atoms.get_potential_energy()
    atoms.positions[0, 0] = x0 - h
    eminus = atoms.get_potential_energy()
    atoms.positions[0, 0] = x0
    fd = (eminus-eplus)/(2*h)
    if not np.isfinite(fd) or abs(fx-fd) > 1e-4:
        raise ValueError("Finite-difference force check failed.")
    rng = np.random.default_rng(SEED)
    MaxwellBoltzmannDistribution(atoms, temperature_K=300, rng=rng, force_temp=True)
    Stationary(atoms)
    warm = Langevin(atoms, 5*units.fs, temperature_K=300,
                    friction=0.01/units.fs, rng=rng, fixcm=False)
    print("1 ps Langevin warm-up at 300 K")
    warm.run(200)
    Stationary(atoms, preserve_temperature=False)
    md = VelocityVerlet(atoms, dt*units.fs)
    edges = np.arange(0, 9.00001, 0.05)
    counts = np.zeros(len(edges)-1)
    pairs = np.triu_indices(n, 1)
    log = []
    print("2 ps NVE trajectory")
    for step in range(0, 400*factor+1, 5*factor):
        if step:
            md.run(5*factor)
        u, k = atoms.get_potential_energy(), atoms.get_kinetic_energy()
        log.append([step*dt/1000, 2*k/((3*n-3)*units.kB), u/n, (u+k)/n])
        # Cubic box, minimum image, unique pairs and exact spherical shells.
        delta = atoms.positions[pairs[0]] - atoms.positions[pairs[1]]
        delta -= box*np.rint(delta/box)
        counts += np.histogram(np.linalg.norm(delta, axis=1), bins=edges)[0]
    t, temp, pot, et = np.array(log).T
    r = (edges[:-1]+edges[1:])/2
    g = counts*atoms.get_volume()/(len(t)*len(pairs[0])*(4*np.pi/3)*np.diff(edges**3))
    peak = float(r[(r>2)&(r<3.5)][np.argmax(g[(r>2)&(r<3.5)])])
    deviation = float(np.max(np.abs(et-et[0]))*1000)
    if not np.isfinite(log).all() or not np.isfinite(g).all() or deviation > 5:
        raise RuntimeError("Nonfinite trajectory or NVE deviation above 5 meV/bead")
    summary = dict(model_sha256=hashlib.sha256(POT.read_bytes()).hexdigest(),
                   beads=n, mass_u=MASS, initial_energy_eV_per_bead=u0,
                   first_Fx_eV_per_A=fx, finite_difference_Fx_eV_per_A=fd,
                   warmup_dt_fs=5, nve_dt_fs=dt, seed=SEED, nve_frames=len(t), nve_mean_K=float(temp.mean()),
                   max_abs_delta_E_meV_per_bead=deviation, first_peak_bin_center_A=peak)
    out.mkdir(exist_ok=True)
    (out/"summary.json").write_text(json.dumps(summary, indent=2)+"\n")
    np.savetxt(out/"thermo.csv", log, delimiter=",", comments="",
               header="NVE_ps,T_K,U_eV_per_bead,E_eV_per_bead")
    np.savetxt(out/"rdf.csv", np.column_stack([r,g]), delimiter=",", comments="", header="r_A,g_r")
    fig, (a,b) = plt.subplots(1, 2, figsize=(9, 3.7), constrained_layout=True)
    a.plot(t, (et-et[0])*1000, color="#007976")
    a.set(xlabel="NVE time (ps)", ylabel="ΔE (meV/bead)", title="Total energy change", xlim=(0,2))
    b.plot(r, g, color="#204f84")
    b.axhline(1, ls=":", color="gray")
    b.set(xlabel="Bead separation (Å)", ylabel="g(r)", title="Bead–bead RDF", xlim=(0,9), ylim=(0,None))
    for ax in (a,b):
        ax.spines[["top","right"]].set_visible(False)
    fig.savefig(out/"demo.png", dpi=200)
    plt.close(fig)
    print(json.dumps(summary, indent=2))
    print("PASS | Short workflow check only. No equilibrium or transport estimate.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--half-step", action="store_true", help="Use 2.5 fs for NVE and write results_half/")
    run(parser.parse_args().half_step)
