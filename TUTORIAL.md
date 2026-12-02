# Adaptive String Method tutorial: ATP hydrolysis in the Zika virus NS3 helicase

**Exploring a QM/MM reaction mechanism and its free energy profile with the Adaptive String Method (ASM) in Amber**

*Adrián García-Martínez · Universitat de València*

This tutorial walks through a real ASM calculation: the DFTB3/MM exploration of ATP hydrolysis in the active site of the Zika virus NS3 helicase (ZIKV NS3h) with single-stranded RNA bound. It is the preliminary exploration behind the B3LYP-D3/MM results published in [J. Am. Chem. Soc. 2026, 148, 37154](https://doi.org/10.1021/jacs.6c11584). All input files and the analysis outputs are in this repository, so every figure below can be regenerated with one command.

---

## Contents

0. [Introduction](#0-introduction)
1. [The system: ZIKV NS3 helicase](#1-the-system-zikv-ns3-helicase)
2. [The method in a nutshell](#2-the-method-in-a-nutshell)
3. [Setting up the calculation](#3-setting-up-the-calculation)
4. [Running and monitoring](#4-running-and-monitoring)
5. [Analysis and results](#5-analysis-and-results)
6. [Troubleshooting and practical tips](#6-troubleshooting-and-practical-tips)
7. [Raw data](#7-raw-data)
8. [References](#8-references)

---

## 0. Introduction

A chemical reaction in an enzyme involves many coordinates at once: bonds that break and form, protons that move, ions that reorganise. Computing a full multidimensional free energy surface over all of them is unaffordable (the *curse of dimensionality*). The string method avoids it: instead of the whole surface it looks for the **minimum free energy path (MFEP)** that connects reactants and products in the space of a few chosen **collective variables (CVs)**, and then computes the free energy only *along* that path.

The quantity we want at the end is the activation free energy, which transition state theory relates to the rate constant:

$$k_{cat} = \frac{k_B T}{h}\, e^{-\Delta G^{\ddagger}/RT}$$

What you will find here:

| Folder | Content |
|---|---|
| [`setup/`](setup) | Everything needed to launch the string: topology, initial structure, CVs, guess, MD template, restraints, launch scripts |
| [`example_replica/`](example_replica) | Input (`3.in`), output (`3.out`) and `3.mdinfo` of one replica, to see what sander prints |
| [`results/`](results) | ASM output: strings, PMFs, convergence, node positions, force constants, replica exchange, and the umbrella-sampling data of every window (`<node>_final.dat.gz`) |
| [`wham/`](wham) | Input and output of the WHAM integration of the PMF |
| [`structures/`](structures) | Active-site PDBs of the stationary points and a multi-model PDB of the whole path |
| [`scripts/`](scripts) | Python scripts that produce every figure of this tutorial |
| [`figures/`](figures) | The figures |

To reproduce all analysis figures (only `numpy` and `matplotlib` are needed):

```bash
pip install -r requirements.txt
bash scripts/make_all_figures.sh
```

---

## 1. The system: ZIKV NS3 helicase

NS3h is the helicase domain of the Zika virus NS3 protein. It unwinds the double-stranded RNA intermediates formed during viral replication, and it is a **molecular motor**: it burns ATP to move along the RNA. It belongs to the DExH-box group of superfamily 2 helicases and has three subdomains. ATP binds in the cleft between the two RecA-like subdomains 1 and 2 (the "engine room"), about 19 Å away from the RNA-binding channel that runs between all three subdomains (Figure 1).

<p align="center"><img src="figures/system_overview.png" width="560"></p>

**Figure 1.** ZIKV NS3 helicase with ssRNA and ATP. The three subdomains are labelled 1–3. ATP sits between the RecA-like domains 1 and 2, about 19 Å from the ssRNA. *Image from the ASM workshop presentation (February 2026).*

ATP hydrolysis in NS3h is stimulated by RNA (about 2.5-fold in ZIKV). In the paper we showed that ssRNA binding restricts the active site to a "closed", catalytically competent conformation. The model used here is the AlphaFold3-predicted ternary complex (NS3h + ssRNA + ATP·Mg²⁺), with canonical β,γ-coordination of Mg²⁺, equilibrated with classical MD:

| | |
|---|---|
| Protein | NS3h, 450 residues, ff14SB |
| RNA | 9-nt ssRNA 5′-AGAGAUCAA-3′, OL3 |
| Ligands | ATP (Meagher et al. parameters) + Mg²⁺ |
| Solvent | 26 969 TIP3P waters, 71 Na⁺, 60 Cl⁻ (150 mM, Li/Merz parameters) |
| Size | 88 448 atoms, box 100.3 × 101.5 × 83.7 Å³ |

The topology numbers the protein residues from 1. The residues that matter here are:

| Topology residue | NS3 numbering | Role |
|---|---|---|
| LYS 33 | Lys200 | Walker A (motif I), binds the phosphates |
| THR 34 | Thr201 | Walker A (motif I) |
| GLU 119 | **Glu286** | catalytic base (DExH motif II) |
| ARG 292 | Arg459 | arginine finger (motif VI) |
| ARG 295 | Arg462 | motif VI arginine |
| ATP 451, MG 452 | — | substrate and catalytic Mg²⁺ |
| WAT 15896 | — | nucleophilic water |
| WAT 593–595 | — | water molecules coordinating Mg²⁺ |

---

## 2. The method in a nutshell

The Adaptive String Method (Zinovjev & Tuñón, *J. Phys. Chem. A* 2017) represents the path as a **string of N nodes** in CV space. Each node is a replica of the full system that runs its own QM/MM MD, restrained to stay close to its position in CV space. The calculation has two stages:

1. **String optimisation.** Every node feels the free energy gradient and moves downhill, while the string is continuously re-parametrised so that nodes stay equally spaced. The force constants of the restraints adapt on the fly, and neighbouring replicas attempt exchanges (replica exchange) to improve sampling. The string converges to the MFEP.
2. **PMF stage.** Once the string is converged, a single **path collective variable `s`** is defined as the progress along the string (units of amu<sup>1/2</sup> Å, because CVs are mass-weighted). Umbrella sampling along `s`, using the converged nodes as windows, gives the **potential of mean force (PMF)**, which ASM integrates on the fly with umbrella integration.

In this calculation: 7 CVs, 90 nodes, DFTB3/MM, 1 fs time step, 300 K.

| Stage | Steps per node | Time per node |
|---|---|---|
| Preparation (pull each node from the reactant structure to its guess position) | 2 000 | 2 ps |
| String optimisation | 27 500 | 27.5 ps |
| PMF stage (umbrella sampling along `s`) | 112 400 | 112.4 ps |
| **Total** (90 nodes ≈ 12.8 ns of DFTB3/MM) | 141 900 | 141.9 ps |

Each replica ran on one CPU core at ~2.3 s per step, i.e. about 3.8 days of wall time on 90 cores.

---

## 3. Setting up the calculation

An ASM calculation needs three groups of files:

1. **Structures and topology** — initial coordinates and `.prmtop`.
2. **String definition** — the CVs, the number of nodes and an initial guess of the path.
3. **Control files** — the MD input of each replica and the files that launch them.

### 3.1 Structures and topology

| File | Description |
|---|---|
| `setup/ZikaNS3h-ssRNA-ATP-protonmassedited.prmtop` | Topology. The mass of the transferred proton (atom 53453) is changed to 2.0 amu (deuterium). |
| `setup/initial_structures/ZikaNS3h-ssRNA-ATP-nvt-1476-reactants.rst7` | Equilibrated reactant structure. All 90 replicas start from it. |
| `setup/qmmm_region.pdb` | The QM region as written by sander (125 QM atoms + 5 link atoms). |

> **Practical tip: deuterate the transferred proton.** Fast O–H vibrations make the string noisy during optimisation and complicate sampling in the PMF stage. Doubling the mass of the proton that is transferred slows them down, and does not change the free energy (it is a thermodynamic property). With ParmEd:
>
> ```
> parmed system.prmtop
> > change MASS @53453 2.0
> > outparm system_mod.prmtop
> ```

Ideally you start from **two** equilibrated structures, one for reactants and one for products, coming from unbiased QM/MM MD (50–100 ps). Here only the reactant state was available, so all nodes start from it and the string ends are allowed to move (`fix_ends = .false.`, see 3.4).

### 3.2 The QM region

The QM region (charge 0) contains the full ATP molecule, Mg²⁺ and its three water ligands, the nucleophilic water, and the side chains of Lys200, Thr201, Glu286, Arg459 and Arg462. It is treated with **DFTB3** and the **3OB-OPhyd** parameter set, optimised for phosphate hydrolysis. Long-range QM/MM electrostatics use PME. Its definition, from `setup/template`:

```
&qmmm
qmmask    = '@479-494, 501-508, 1893-1901, 4548-4565, 4598-4615, 7074-7117, 53451-53453, 7542-7550',
qmcharge  = 0,
qmshake   = 0,
qm_theory = DFTB3,
dftb_slko_path = '/path/to/dftb3_par_OPhyd',
qm_ewald  = 1,
qm_pme    = 1,
writepdb  = 1,
qmcut     = 10.0
/
```

| Atoms | Group |
|---|---|
| 479–494, 501–508 | side chains of Lys200 and Thr201 |
| 1893–1901 | side chain of Glu286 |
| 4548–4565, 4598–4615 | side chains of Arg459 and Arg462 |
| 7074–7117 | ATP + Mg²⁺ |
| 53451–53453 | nucleophilic water |
| 7542–7550 | three water molecules bound to Mg²⁺ |

### 3.3 Collective variables (`setup/CVs`)

The CV file starts with the number of CVs, followed by one `$COLVAR` block per CV. The available types are `BOND`, `ANGLE`, `DIHEDRAL` and `PPLANE`. The optional `box` keyword limits the range a CV can explore (here CV3 is kept between 1.0 and 3.5 Å).

```
7
$COLVAR
COLVAR_type = "BOND"
atoms = 1900, 53453     ! CV1: GLU119@OE1 (Glu286) - WAT15896@H2 (nucleophilic water)
$END

$COLVAR
COLVAR_type = "BOND"
atoms = 53453, 53451     ! CV2: WAT15896@H2 - WAT15896@O
$END

$COLVAR
COLVAR_type = "BOND"
atoms = 53451, 7075     ! CV3: WAT15896@O - ATP451@PG
box = 1.0, 3.5
$END

$COLVAR
COLVAR_type = "BOND"
atoms = 7075, 7078     ! CV4: ATP451@PG - ATP451@O3B
$END

$COLVAR
COLVAR_type = "BOND"
atoms = 7117, 7077    ! CV5: MG452 - ATP451@O3G
$END

$COLVAR
COLVAR_type = "BOND"
atoms = 53453, 7077    ! CV6: WAT15896@H2 - ATP451@O3G
$END

$COLVAR
COLVAR_type = "PPLANE"
atoms = 7075, 7074, 7076, 7077   ! CV7: ATP451@PG vs plane of O1G, O2G, O3G (P-gamma inversion)
$END
```

| CV | Type | Atoms | Names in the topology | Describes |
|---|---|---|---|---|
| CV1 | BOND | 1900, 53453 | GLU119@OE1 – WAT15896@H2 | proton transfer to the base (Glu286) |
| CV2 | BOND | 53453, 53451 | WAT15896@H2 – WAT15896@O | O–H bond of the nucleophilic water |
| CV3 | BOND | 53451, 7075 | WAT15896@O – ATP451@PG | nucleophilic attack |
| CV4 | BOND | 7075, 7078 | ATP451@PG – ATP451@O3B | Pγ–Oβγ bond cleavage |
| CV5 | BOND | 7117, 7077 | MG452 – ATP451@O3G | Mg²⁺ coordination of the γ-phosphate |
| CV6 | BOND | 53453, 7077 | WAT15896@H2 – ATP451@O3G | proton transfer to the γ-phosphate |
| CV7 | PPLANE | 7075, 7074, 7076, 7077 | ATP451@PG vs plane of O1G, O2G, O3G | Pγ pyramidalization (umbrella inversion) |

<p align="center"><img src="figures/cv_definition.png" width="900"></p>

**Figure 2.** The seven collective variables on the reactant structure. Dashed lines are distances between non-bonded atoms; CV2 and CV4 are covalent bonds at the reactant state and are highlighted in their colour. The violet triangle is the plane of the three γ-oxygens used by the PPLANE coordinate (CV7). Rendered with PyMOL from `setup/initial_structures/*.rst7`.

<p align="center"><img src="figures/cv_scheme_2d.png" width="640"></p>

**Figure 3.** The same CVs as a 2D scheme (O<sub>1</sub> = O3G, the γ-oxygen bound to Mg²⁺). *From the ASM workshop presentation; the colours differ from Figure 2.*

### 3.4 String definition (`setup/STRING` and `setup/guess`)

This calculation used the sander implementation of ASM that predates Amber 24 ([string-amber](https://github.com/kzinovjev/string-amber), here an Amber 18 build). In that version the string is switched on by the presence of a file called `STRING` in the working directory:

```
$STRINGSETUP
dir = "results/"
remove_z_bias = .false.
fix_ends = .false.
preparation_steps = 2000
guess_file = "guess"
$END
```

| Keyword | Meaning |
|---|---|
| `dir` | folder where all ASM output is written |
| `fix_ends` | `.false.` lets the end nodes move (needed here, since the product state was not equilibrated) |
| `preparation_steps` | MD steps used to pull each node from the initial structure to its position on the guess (2000 steps = 2 ps) |
| `guess_file` | file with the initial guess of the path |

From **Amber 24** ASM is included in sander by default: the `STRING` file is no longer needed, you add `asm = 1` to `&cntrl` and the same options in an `&asm` namelist of the MD input, for example:

```
&asm
  CV_file = "CVs",
  guess_file = "guess",
  dir = "results/",
  preparation_steps = 2000,
  fix_ends = .false.,
/
```

Check the ASM section of the Amber manual of your version for the complete list of options (`REX_period`, `output_period`, `buffer_size`, `only_PMF`, ...).

**The guess** (`setup/guess`) gives a rough path as a few points in CV space. The first line is the number of points; then each row is a point and each column a CV, in the order of the `CVs` file. ASM interpolates it onto the 90 nodes (the result is `results/0.string`).

```
4
1.84672e+00  9.85444e-01  3.01089e+00  1.74446e+00  2.05955e+00  2.37092e+00 -3.49478e-01
1.56         0.98         2.50         2.50         2.06         2.52         0.0
0.98         2.00         1.66         3.50         2.07         2.00         0.4
1.66769e+00  2.50703e+00  1.65174e+00  3.21541e+00  2.28023e+00  9.95579e-01  3.67089e-01
```

| Point | Chemical meaning |
|---|---|
| 1 | reactants: average CV values from QM/MM MD of the reactant state |
| 2 | Pγ–Oβγ broken and water approaching a planar PO₃ (CV7 = 0): metaphosphate-like |
| 3 | proton on Glu286 (CV1 = 0.98), Ow–Pγ formed: ADP + HPO₄²⁻ + GluH |
| 4 | products: proton moved from Glu286 to the γ-phosphate oxygen (CV6 ≈ 1.0): ADP + H₂PO₄⁻ |

> **Practical tip.** After launching, plot `results/0.string` (the guess interpolated on the nodes) to check that the guess is what you meant. The end points can be pushed slightly deeper into the reactant and product basins (e.g. a bond of 1.0 Å written as 0.9 Å) so that the minima of the PMF are well resolved.

### 3.5 MD input of each replica (`setup/template` and `setup/restr`)

All replicas share the same input, except the random seed `ig` (the `XXXXX` placeholder):

```
QM/MM input string
&cntrl
  imin      = 0,        ! molecular dynamics (no minimization)
  ntf       = 1,        ! all bonded interactions are computed (needed with ntc = 1)
  ntc       = 1,        ! no SHAKE: X-H bonds must be free to break (proton transfers)
  temp0     = 300.0,    ! target temperature (K)
  tempi     = 300.0,    ! initial temperature (K): velocities assigned at random
  ntt       = 3,        ! Langevin thermostat
  ntx       = 1,        ! read coordinates only (no velocities) from the -c file
  ntb       = 1,        ! periodic boundary conditions at constant volume
  cut       = 10.0,     ! non-bonded cutoff (Angstrom)
  dx0       = 0.001,    ! initial step of a minimization (not used in MD)
  gamma_ln  = 5.0,      ! Langevin collision frequency (ps^-1)
  nstlim    = 2000000,  ! maximum number of steps; the run is stopped by hand
  dt        = 0.001,    ! time step (ps) = 1 fs
  ntpr      = 100,      ! energies written to mdout/mdinfo every 100 steps
  ntwx      = 100,      ! coordinates written to the trajectory every 100 steps
  ntwr      = 100,      ! restart file written every 100 steps
  ntxo      = 1,        ! ASCII (formatted) restart file
  ifqnt     = 1,        ! QM/MM calculation (&qmmm namelist)
  nmropt    = 1,        ! read the restraints of the DISANG file
  ig        = XXXXX     ! random seed, replaced by in.sh
/
&qmmm
  ... (see 3.2)
/
&wt type='END' /
DISANG=restr
```

`setup/restr` adds flat-bottom restraints that keep the three water molecules in the Mg²⁺ coordination sphere: no force below 2.4 Å and a wall of 30 kcal mol⁻¹ Å⁻² above it.

```
&rst
iat = 7117, 7542              !Restrain to keep coordination sphere of Mg
r1 = 1.0, r2=2.0, r3=2.4, r4=10.0,
rk2=0,rk3=30,
/
(same for atoms 7545 and 7548)
```

> **Why the walls?** In early attempts some Mg²⁺-bound waters drifted away or lost protons, which destabilised the whole active site and made nodes "explode". An upper wall on the Mg–O distances fixes it without biasing the reaction.

### 3.6 Launch files (`setup/in.sh`, `setup/group_file`, `setup/string.cmd`)

`in.sh` writes one input per node (`1.in` … `90.in`, each with its own random seed) and the groupfile, with one sander command line per node:

```bash
#!/bin/bash
# Writes one MD input per string node (1.in ... N.in, each with a random seed)
# and the groupfile with one sander command line per node.
N=90
top=ZikaNS3h-ssRNA-ATP-protonmassedited.prmtop
crd=initial_structures/ZikaNS3h-ssRNA-ATP-nvt-1476-reactants.rst7

rm -f group_file
for i in $(seq 1 $N); do
    sed "s/XXXXX/$RANDOM/" template > $i.in
    echo "-O -i $i.in -o $i.out -p $top -c $crd -r $i.rst -x $i.nc -inf $i.mdinfo" >> group_file
done
```

`string.cmd` is the SLURM script: one MPI task (one core) per node.

```bash
#!/bin/bash
#SBATCH --job-name=asm_dftb3
#SBATCH --ntasks=90              # one MPI task per string node
#SBATCH --cpus-per-task=1

module load amber                # an Amber build with the Adaptive String Method
ulimit -s unlimited

mkdir -p results                 # ASM output folder (dir in the STRING file)
bash in.sh
srun sander.MPI -ng 90 -groupfile group_file
```

To run it, copy `setup/` to your cluster, set `dftb_slko_path` in `template` to your copy of the 3OB-OPhyd parameters, adapt the `module` line and `sbatch string.cmd`.

---

## 4. Running and monitoring

When the job starts, each `N.out` prints a string header (see `example_replica/3.out`):

```
---String method------------------
   Number of CVs                  7
   Number of nodes               90
   Node                           3
----------------------------------
```

During the first 2000 steps (preparation) `results/` stays almost empty. Then ASM writes, every 100 steps, a new `results/<step>.string`, and every 2000 steps (`buffer_size`) a preliminary `results/<step>.PMF`.

`scripts/check_run.sh` summarises the state of a run (number of CVs and nodes, `vlimit exceeded` warnings, last string and PMF files, last RMSD):

```bash
cd /path/to/run && bash /path/to/scripts/check_run.sh 90
```

A `vlimit exceeded` warning means that atoms are moving too fast: that replica is about to explode.

**Stopping the string optimisation.** When the string has converged (Section 5.1), create a file named `STOP_STRING` in the run folder. It contains the interval of steps (first and last) over which the string and the force constants are averaged, for example the last few ps of the optimisation:

```
21000
27000
```

ASM then writes the averaged string (`0_final.string`, `0_final_CV.string`), the window parameters (`final_parameters.dat`) and switches to the PMF stage, whose files carry the suffix `_final` (`<node>_final.dat`, `<step>_final.PMF`, `plot_final.REX`, ...).

---

## 5. Analysis and results

Every plot can be made with a one-line gnuplot command (handy on the cluster) or with the Python scripts in `scripts/`, which produce the figures shown here. Run the Python scripts from anywhere; by default they read `results/` and `wham/` and write into `figures/`.

### 5.1 Convergence of the string (`convergence.dat`)

Two columns: step and RMSD (amu<sup>1/2</sup> Å) between the current string and its previous states.

```gnuplot
gnuplot> p 'results/convergence.dat' u 1:2 w l lw 2
```

```bash
python scripts/plot_convergence.py
```

<p align="center"><img src="figures/convergence.png" width="560"></p>

**Figure 4.** String RMSD along the optimisation. It drops quickly in the first 2–3 ps, slowly decreases while the string settles, and stays around 0.1 amu<sup>1/2</sup> Å during the last ~2 ps. The string optimisation was stopped at 27.5 ps. The last point is always zero because the RMSD is measured against the final string.

We consider the string converged when the RMSD stays below ~0.1 amu<sup>1/2</sup> Å for 1.5–2 ps.

### 5.2 Evolution of the string (`<step>.string`)

Each `<step>.string` file has one row per node and one column per CV. Plotting several of them on top of each other shows how the path moves:

```gnuplot
gnuplot> p for [i=21000:27000:100] for [j=1:7] 'results/'.i.'.string' u j w l notitle
```

```bash
python scripts/plot_string_evolution.py --every 2500
```

<p align="center"><img src="figures/string_evolution.png" width="900"></p>

**Figure 5.** Each panel is one CV along the 90 nodes. Dashed grey: initial guess (`0.string`). Blue: snapshots every 2.5 ps (light to dark = early to late). Black: converged string (`0_final_CV.string`). The biggest corrections to the guess are in the timing of the proton transfers (CV1, CV2, CV6) and in the Pγ–Oβγ distance in the product region (CV4).

### 5.3 Node positions, force constants and replica exchange

| File | Content |
|---|---|
| `node_positions.dat` | one row per output step, one column per node: position of each node along the path, scaled to [0, 1] |
| `force_constants.dat` | same layout: adaptive force constant of each node |
| `final_parameters.dat` | final `s` position and force constant of every node (used as umbrella windows) |
| `plot.REX`, `plot_final.REX` | step + one column per replica: the node each replica is on (string / PMF stage) |
| `histogram.REX`, `histogram_final.REX` | accepted exchanges between each pair of neighbouring nodes |
| `exchanges.REX`, `exchanges_final.REX` | log of the exchange attempts |

```gnuplot
gnuplot> p for [i=1:90] 'results/node_positions.dat' u i w l notitle
gnuplot> p for [i=2:91] 'results/plot_final.REX' u 1:i w l notitle
```

```bash
python scripts/plot_nodes_and_rex.py              # PMF-stage replica exchange
python scripts/plot_nodes_and_rex.py --stage string
```

<p align="center"><img src="figures/nodes_and_rex.png" width="900"></p>

**Figure 6.** Top left: node positions stay parallel and equally spaced, so 90 nodes are enough to describe this path (erratic positions, or several nodes collapsing on the same place, would mean too few nodes). Top right: the force constants start at ~210 and spread to 80–225 kcal mol⁻¹ amu⁻¹ Å⁻² during the optimisation, adapting to the local curvature of the free energy (the averaged values used for the umbrella windows, in `final_parameters.dat`, range from 92 to 263). Bottom left: during the PMF stage each replica random-walks along a stretch of the string (four replicas highlighted). Bottom right: all neighbouring pairs exchange regularly (130–340 accepted exchanges), with no bottleneck along the path.

### 5.4 Sorting the final structures

Because of replica exchange, replica *i* does not end on node *i*. The last line of `plot.REX` (or `plot_final.REX`) tells which node each replica occupies. `scripts/sort_structures.py` copies `<replica>.rst` to `sorted/<node>.rst`:

```bash
cd /path/to/run
python /path/to/scripts/sort_structures.py --rex results/plot_final.REX
```

The node structures distributed with this repository (see Section 7) were sorted in this way at the end of the PMF stage (141.9 ps). `scripts/extract_structures.py` checks the sorting by computing the 7 CVs of every `sorted/<node>.rst` and finding the closest node of the converged string. It also writes active-site PDB files of the stationary points and a multi-model PDB of the whole path:

```bash
python scripts/extract_structures.py --sorted /path/to/sorted
```

For these structures the closest node is always within 2 nodes of the expected one (median 1), as expected from thermal fluctuations; see `structures/node_cv_check.dat`. To watch the reaction, open `structures/string_path_active_site.pdb` in VMD, PyMOL or ChimeraX and play the models (model number = node).

### 5.5 The potential of mean force

**The converged path.** When the string optimisation is stopped, ASM averages the string and writes the files that define the path collective variable `s` used from then on:

| File | Content |
|---|---|
| `0_final.string` | averaged string: one row per node, one column per CV (first 90 lines), followed by the inverse metric tensor M⁻¹ of every node (lower triangle, 7 rows per node). M⁻¹ defines the distance in CV space (units amu<sup>1/2</sup> Å) used to measure the progress along the path. |
| `0_final_CV.string` | the same string with the position `s` of each node in the first column |
| `final_parameters.dat` | position `s0` and force constant `K_s` of every node, i.e. the umbrella windows of the PMF stage |

**Umbrella sampling along `s`.** In the PMF stage the string no longer moves: every node becomes an umbrella-sampling window with a harmonic bias ½K<sub>s</sub>(s − s0)² on the path CV, plus a wall ½K<sub>z</sub>z² (for z > 0) on the distance `z` from the path, which keeps the system close to the string. Each node writes its sampling, one line per MD step, to `results/<node>_final.dat`. In this repository these files are gzipped (`results/<node>_final.dat.gz`, 112 356 steps per window); `gunzip results/*_final.dat.gz` restores the original files. Their format:

| Line / column | Content |
|---|---|
| line 1 | window parameters: `K_s  s0  K_z  z0` (K in kcal mol⁻¹ amu⁻¹ Å⁻², z0 = 0) |
| column 1 | `s`, progress along the path (amu<sup>1/2</sup> Å) |
| column 2 | `z`, distance from the path (amu<sup>1/2</sup> Å) |
| columns 3–9 | instantaneous values of CV1–CV7 |
| columns 10–16 | CV1–CV7 of the node on the string (constant during the PMF stage) |
| columns 17–23 | string-update term of the node (only meaningful while the string moves) |

```bash
zcat results/38_final.dat.gz | head -3       # window of node 38 (TS1)
python scripts/plot_sampling.py              # histograms of s in every window
```

<p align="center"><img src="figures/sampling.png" width="900"></p>

**Figure 7.** Left: distribution of `s` sampled in each of the 90 windows (light to dark = reactants to products). Neighbouring windows overlap all along the path, which is what umbrella integration and WHAM need to join them into a single profile. Right: distance from the path `z` in every window: the system stays close to the string (median ≈ 0.11 amu<sup>1/2</sup> Å) at all points of the reaction.

**Umbrella integration (ASM).** ASM computes the PMF itself during the PMF stage with **umbrella integration** (Kästner & Thiel). Every 2000 steps it takes all the sampling collected so far and, for each window, the mean ⟨s⟩ and variance σ² of `s`. Assuming that the unbiased distribution in each window is Gaussian, the mean force at any point ξ is

$$\frac{\partial A}{\partial s}\bigg|_{\xi} = \frac{RT\,(\xi - \langle s \rangle)}{\sigma^2} - K_s\,(\xi - s_0)$$

The mean forces of all windows are combined, weighted by how much each window samples ξ, and integrated along `s` to give the PMF. The result is written to `results/<step>_final.PMF`. Columns: `s`, number of samples in the bin, population, mean force, its 95 % confidence interval, **PMF** and its 95 % CI.

```gnuplot
gnuplot> p for [i=20000:112000:20000] 'results/'.i.'_final.PMF' u 1:6 w l lw 2 title ''.i
```

**WHAM as an alternative.** The same windows can also be integrated separately, outside ASM, with the Weighted Histogram Analysis Method (Grossfield's implementation). `scripts/prepare_wham.py` converts the ASM output into WHAM input: for every window it takes `s` (first column of `results/<node>_final.dat.gz`) every 100 steps and writes `wham/<node>.dat`, and it builds the metadata file from `final_parameters.dat`:

```
wham/meta:   <file>   <window centre s0>   <force constant K_s>
1.dat 0.00000E+00 0.92091E+02
2.dat 0.11279E+00 0.10327E+03
...
```

```bash
python scripts/prepare_wham.py
cd wham
wham 0 10.20 150 0.000001 300 0 meta PMF 100 1 > out
#    min  max bins tolerance T  pad  meta  output  bootstrap-trials  seed
```

`wham/PMF` contains the free energy (kcal/mol) and its bootstrap error (100 Monte Carlo trials); `wham/out` is the WHAM log. `wham/PMF_old_wham` is an earlier integration with the WHAM program of the group's string scripts, kept for reference.

```gnuplot
gnuplot> p 'wham/PMF' u 1:2:3 w yerrorlines
```

```bash
python scripts/plot_pmf.py                 # x axis: s
python scripts/plot_pmf.py --normalized    # x axis: RC = (s - smin)/(smax - smin), as in the paper
```

<p align="center"><img src="figures/pmf.png" width="900"></p>

**Figure 8.** Left: PMF obtained by ASM with umbrella integration after 20, 40, 80, 100 and 112 ps of sampling per window. Right: final umbrella-integration PMF (112 ps) and the WHAM PMF of the same sampling (shaded: bootstrap error). Stationary points of the WHAM profile are labelled with their free energy in kcal/mol.

| Point | s (amu<sup>1/2</sup> Å) | ΔG WHAM (kcal/mol) | ΔG umbrella integration (kcal/mol) | Node |
|---|---|---|---|---|
| R | 0.24 | 0.0 | 0.0 | 3 |
| TS1 | 4.11 | **11.6** | **11.6** | 38 |
| INT | 6.70 | 4.4 | 5.2 | 60 |
| TS2 | 9.21 | 6.2 | 8.4 | 83 |
| P | 10.17 | 2.8 | 4.6 | 90 |

Both methods give the same rate-limiting barrier. The WHAM profile is smoother in the second half of the path, and it is the one used below to discuss the mechanism.

### 5.6 The reaction mechanism

The CV values along the converged string tell us what happens at each stage of the reaction.

```bash
python scripts/plot_cvs_along_path.py
```

<p align="center"><img src="figures/cvs_along_path.png" width="700"></p>

**Figure 9.** Top: WHAM PMF. Bottom: CV values at each node of the converged string (`0_final_CV.string`). Dotted lines mark TS1 and TS2.

<p align="center"><img src="figures/mechanism_snapshots.png" width="1000"></p>

**Figure 10.** Active site of the string nodes closest to each stationary point (files in `structures/`), with the key distances in Å.

Reading Figures 9 and 10 from left to right:

1. **R → TS1: dissociative phosphoryl transfer.** The Pγ–Oβγ bond breaks first (CV4 goes from 1.77 to 2.6 Å) while the γ-phosphate flattens (CV7 goes from −0.31 Å to ≈0). A shoulder at s ≈ 2.2–2.8 (~8.5–8.8 kcal/mol; Pγ–Oβγ ≈ 2.3–2.5 Å, CV7 ≈ −0.1 to −0.05 Å) corresponds to a nearly planar, metaphosphate-like PO₃. The barrier top, **TS1 (11.6 kcal/mol)**, is the nucleophilic attack of the water on this metaphosphate (Ow–Pγ = 2.1 Å, Pγ–Oβγ = 2.6 Å). The water is still intact (O–H = 1.03 Å).
2. **TS1 → INT: activation of the water by Glu286.** Right after TS1, and downhill, the water transfers a proton to Glu286 (CV1 → 1.0 Å, CV2 → 1.7 Å) as the Ow–Pγ bond forms (1.72 Å). INT (4.4 kcal/mol) is ADP + HPO₄²⁻ with Glu286 protonated.
3. **INT → TS2 → P: regeneration of the base.** The proton is relayed from Glu286 to the γ-phosphate oxygen bound to Mg²⁺ (CV6 → 1.0 Å, CV1 grows again), crossing a small barrier (**TS2**, 6.2 kcal/mol, 1.8 kcal/mol above INT). The product is ADP + H₂PO₄⁻ with Glu286 deprotonated again (2.8 kcal/mol). The positive reaction free energy is expected at this point: release of the phosphate from the active site makes the overall process favourable.

The rate-limiting step is therefore the nucleophilic attack following P–O cleavage, with a DFTB3/MM barrier of 11.6 kcal/mol.

**From DFTB3 to DFT.** DFTB3 is fast enough to optimise the string (which takes thousands of steps per node), but not accurate enough for the final barrier. In the paper this converged DFTB3/MM path and its equilibrated node structures were used as the initial guess and initial structures of a second string at the **B3LYP-D3/6-31G\*/MM** level (with `preparation_steps = 0` and `fix_ends = .false.`). The mechanism is the same (dissociation of Pγ–Oβ, planar metaphosphate, then rate-limiting attack of the water) and the barrier rises to **13.6 ± 0.7 kcal/mol** (14.1 ± 0.7 with revPBE0-D3), close to the experimental 16.9 kcal/mol for RNA-stimulated hydrolysis.

---

## 6. Troubleshooting and practical tips

**The string converges too slowly or is noisy.**
Give the transferred protons the mass of deuterium (Section 3.1). Check `node_positions.dat`: if nodes cross or bunch together, use more nodes.

**A node "explodes" (the replica crashes).**
Quick fix: sort the latest structures, replace the failed node by the structure of a neighbouring node, and restart the string from the last `<step>.string`. Proper fix: sort the trajectories of each node (`.nc` files, 1 frame every 100 steps here), follow the failed node and find what went wrong; then prevent it with a restraint. In this system, water molecules leaving the Mg²⁺ coordination sphere were the culprit, hence `setup/restr` (Section 3.5).

**No minimum at the reactant or product end of the PMF.**
Check that no CV hits the limit of its `box`; widen it if needed. Check that no restraint is blocking a CV. Push the guess end points deeper into the basins. In this run the PMF is still going down at the product end (Figure 8): the product basin is not completely resolved, and the end of the guess could have been pushed a bit further.

**Spiky or noisy PMF.**
Integrate the same umbrella sampling with WHAM (Section 5.5) to check the umbrella-integration profile. Check that neighbouring windows overlap (`scripts/plot_sampling.py`) and look at the sampling of every CV in the `<node>_final.dat` files.

**Instabilities during the PMF stage** (the system drifts away from the path).
Rule of thumb: use the middle of the distribution of `force_constants.dat` as the force constant orthogonal to the path (`force_constant_d`) and restart the PMF stage only (`only_PMF`).

**Restarting only the PMF stage.**
Keep `0_final.string` and `final_parameters.dat` in `results/`, start from the sorted structures and set `only_PMF = .true.`.

---

## 7. Raw data

The umbrella-sampling data of the PMF stage are part of the repository (`results/<node>_final.dat.gz`, Section 5.5). The other heavy files are attached as compressed archives to the **GitHub Release** of this repository. Extract them in the repository root and they land in the right folder:

| Archive | Content | Size |
|---|---|---|
| `string_stage_sampling.tar.gz` | `results/<node>.dat`: CV samples of the string optimisation | 0.16 GB |
| `sorted_node_structures.tar.gz` | `sorted/<node>.rst`: full-system structure of every node at the end of the PMF stage | 0.24 GB |
| `replica_md_outputs.tar.gz` | `replicas/<replica>.in/.out/.mdinfo`: sander input and output of every replica | 0.01 GB |

```bash
tar -xzf sorted_node_structures.tar.gz      # creates sorted/<node>.rst
sha256sum -c SHA256SUMS.txt                 # optional integrity check
```

Trajectories (`.nc`) are not included.

---

## 8. References

- A. García-Martínez, J. J. Ruiz-Pernía, I. Tuñón. Tuning the ZIKV NS3 Helicase Motor Activity through Magnesium Coordination and RNA-Driven Allostery. *J. Am. Chem. Soc.* **2026**, 148, 37154–37166. [doi:10.1021/jacs.6c11584](https://doi.org/10.1021/jacs.6c11584)
- A. García-Martínez, K. Zinovjev, J. J. Ruiz-Pernía, I. Tuñón. Conformational Changes and ATP Hydrolysis in Zika Helicase: The Molecular Basis of a Biomolecular Motor Unveiled by Multiscale Simulations. *J. Am. Chem. Soc.* **2023**, 145, 24809–24819.
- K. Zinovjev, I. Tuñón. Adaptive Finite Temperature String Method in Collective Variables. *J. Phys. Chem. A* **2017**, 121, 9764–9772. [doi:10.1021/acs.jpca.7b10842](https://doi.org/10.1021/acs.jpca.7b10842)
- ASM code and original tutorial: [github.com/kzinovjev/string-amber](https://github.com/kzinovjev/string-amber)
- C. Ramos, Adaptive String Method tutorial: [carlosramosg.com/string-method](https://carlosramosg.com/string-method)
- M. Gaus, Q. Cui, M. Elstner. DFTB3: Extension of the Self-Consistent-Charge Density-Functional Tight-Binding Method (SCC-DFTB). *J. Chem. Theory Comput.* **2011**, 7, 931–948.
- M. Gaus, X. Lu, M. Elstner, Q. Cui. Parameterization of DFTB3/3OB for Sulfur and Phosphorus for Chemical and Biological Applications. *J. Chem. Theory Comput.* **2014**, 10, 1518–1537.
- J. Kästner, W. Thiel. Bridging the gap between thermodynamic integration and umbrella sampling provides a novel analysis method: "Umbrella integration". *J. Chem. Phys.* **2005**, 123, 144104.
- J. Kästner, W. Thiel. Analysis of the statistical error in umbrella sampling simulations by umbrella integration. *J. Chem. Phys.* **2006**, 124, 234106.
- A. Grossfield. WHAM: the weighted histogram analysis method, version 2.0.11. [membrane.urmc.rochester.edu/?page_id=126](http://membrane.urmc.rochester.edu/?page_id=126)
- S. Kumar, J. M. Rosenberg, D. Bouzida, R. H. Swendsen, P. A. Kollman. The Weighted Histogram Analysis Method for Free-Energy Calculations on Biomolecules. *J. Comput. Chem.* **1992**, 13, 1011–1021.
