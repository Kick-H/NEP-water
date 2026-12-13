# Demo-256 | CGNEP-MB-pol on a CPU

[Download Demo-256.zip](https://raw.githubusercontent.com/Kick-H/NEP-water/main/CGNEP-MB-pol/Demo-256/Demo-256.zip) · [中文说明](README.zh-CN.md)

Check a force component against a numerical derivative of the energy, then compare two integration time steps for 256 single-site water molecules. The archive includes the potential, a periodic configuration, the script and reference results. No training or GPU is required.

## Run

Extract the archive and run these commands inside `Demo-256` in a fresh Python environment. We tested Python 3.13. A C++ compiler may be needed if pip builds Calorine from source.

```sh
python -m pip install -r requirements.txt
python example/demo.py
python example/demo.py --half-step
```

Both runs use ASE and Calorine's CPUNEP. Read `summary.json` first, then inspect `demo.png`, `thermo.csv` and `rdf.csv` in the corresponding output directory. Repeating a run replaces its output files.

| NVE step | Steps | Output | Reference | Max. sampled change in total energy per bead |
|---|---:|---|---|---:|
| 5 fs | 400 | `example/results/` | `reference/` | 0.0528 meV |
| 2.5 fs | 800 | `example/results_half/` | `reference_half/` | 0.0131 meV |

![Energy change and bead radial distribution for the 5 fs reference run](reference/demo.png)

## What to check

1. **Inputs.** `example/model.xyz` contains the first mapped training configuration wrapped into a cubic box of side 20.2 Å. Each `W` denotes one water molecule. Set its mass to 18.015 u in any other MD code. ASE would otherwise assign the elemental mass of tungsten.
2. **Energy and force.** Expect −0.53660934 eV per bead and +0.34099799 eV/Å for the first bead's x force. The script checks these values to an absolute tolerance of 2 × 10⁻⁵ in the respective units. It also displaces that bead by ±0.0001 Å and checks the negative central difference of the total potential energy against the analytic force to within 10⁻⁴ eV/Å.
3. **NVE comparison.** Each run starts with the same seeded 1 ps Langevin warm-up at a target of 300 K (200 steps of 5 fs). After removing center-of-mass motion, velocity Verlet advances 2 ps at fixed volume. Only the NVE step changes. The script samples every 25 fs, including time zero, and reports the largest absolute change relative to the initial NVE total energy divided by 256. The 5 meV per bead abort threshold catches large numerical errors.
4. **Interpretation.** The reference NVE mean temperatures are 285.5 and 282.8 K, respectively. The first bead–bead RDF peak falls in the 2.775 Å bin (width 0.05 Å, search interval 2–3.5 Å). Results can vary by platform. These short trajectories check the workflow. Equilibrium structure, transport coefficients and melting require separate simulations. The initial configuration belongs to the training set.

The reference runs used Python 3.13.9, Calorine 3.3, ASE 3.27.0, NumPy 2.3.5 and Matplotlib 3.10.6. The included `nep.txt` matches the [public training potential](https://github.com/Kick-H/NEP-water/tree/5a0c3ee405219191625205f83fe694fa42762a4f/CGNEP-MB-pol/CGNEP-training). Each summary records its SHA-256 digest.

## Optional GPUMD input

With a CUDA build of GPUMD, run `gpumd` from `example/` to use `run.in` and `model.xyz`. This template has its own velocity initialization and thermostat. Only the Python workflow was tested here.

## Citation

Ke Xu et al., [CGNEP-MB-pol: A Single-Site Coarse-Grained Machine Learning Potential for Water](https://doi.org/10.1002/mgea.70083), *Materials Genome Engineering Advances* **4**, e70083 (2026). [BibTeX](CGNEP-MB-pol.bib)
