# ASM tutorial: ATP hydrolysis in the Zika virus NS3 helicase

Input files, results and a step-by-step tutorial of an **Adaptive String Method (ASM)** QM/MM calculation in Amber: the mechanism and free energy profile (PMF) of ATP hydrolysis in the Zika virus NS3 helicase (ZIKV NS3h) with ssRNA bound, at the **DFTB3/MM** level.

This is the preliminary DFTB3/MM exploration behind the B3LYP-D3/MM results of:

> A. García-Martínez, J. J. Ruiz-Pernía, I. Tuñón. *Tuning the ZIKV NS3 Helicase Motor Activity through Magnesium Coordination and RNA-Driven Allostery.* J. Am. Chem. Soc. **2026**, 148, 37154–37166. [doi:10.1021/jacs.6c11584](https://doi.org/10.1021/jacs.6c11584)

**➡️ Start with the [tutorial](TUTORIAL.md).**

<p align="center"><img src="figures/cv_definition.png" width="820"></p>
<p align="center"><img src="figures/pmf.png" width="820"></p>

## At a glance

| | |
|---|---|
| System | ZIKV NS3h + 9-nt ssRNA + ATP·Mg²⁺, 88 448 atoms (AlphaFold3 ternary model) |
| QM region | ATP, Mg²⁺ + 3 waters, nucleophilic water, side chains of Lys200, Thr201, Glu286, Arg459, Arg462 (125 atoms + 5 link atoms) |
| Level | DFTB3 (3OB-OPhyd) / ff14SB + OL3 + TIP3P |
| String | 7 CVs, 90 nodes, 27.5 ps of string optimisation + 112 ps of umbrella sampling per node (PMF by umbrella integration, and WHAM) |
| Result | dissociative mechanism; rate-limiting nucleophilic attack after Pγ–Oβγ cleavage, ΔG‡ = 11.6 kcal/mol (DFTB3/MM) |

## Repository layout

```
├── TUTORIAL.md          the tutorial
├── setup/               inputs: topology, initial structure, CVs, guess, MD template, restraints, launch scripts
├── example_replica/     input/output of one replica (3.in, 3.out, 3.mdinfo)
├── results/             ASM output: *.string, *.PMF, convergence.dat, node_positions.dat, force_constants.dat, *.REX,
│                        and the umbrella-sampling data of every window (<node>_final.dat.gz)
├── wham/                WHAM input (meta, <node>.dat) and output (PMF)
├── structures/          active-site PDBs of R, TS1, INT, TS2, P and a multi-model PDB of the whole path
├── scripts/             Python/bash scripts that make every figure
└── figures/             figures of the tutorial
```

## Quick start

```bash
git clone https://github.com/adrian55garcia/ASM-tutorial-ZIKV-NS3h.git   # ~600 MB
cd ASM-tutorial-ZIKV-NS3h
pip install -r requirements.txt        # numpy + matplotlib
bash scripts/make_all_figures.sh       # regenerates figures/*.png from results/ and wham/
```

## Raw data

The umbrella-sampling data of all 90 windows are in `results/<node>_final.dat.gz` (format described in [Section 5.5 of the tutorial](TUTORIAL.md#55-the-potential-of-mean-force)). The CV samples of the string optimisation, the full-system node structures and the replica outputs (≈0.4 GB compressed) are attached to the [GitHub Release](../../releases) of this repository; see [Section 7 of the tutorial](TUTORIAL.md#7-raw-data).

## Citation

If you use these files, please cite the paper above and the ASM method:

> K. Zinovjev, I. Tuñón. *Adaptive Finite Temperature String Method in Collective Variables.* J. Phys. Chem. A **2017**, 121, 9764–9772. [doi:10.1021/acs.jpca.7b10842](https://doi.org/10.1021/acs.jpca.7b10842)

## Acknowledgements

The format of this tutorial is inspired by the [ASM tutorial of Carlos Ramos](https://carlosramosg.com/string-method) and the [string-amber](https://github.com/kzinovjev/string-amber) documentation of Kirill Zinovjev.

## License

Scripts: MIT (see [LICENSE](LICENSE)). Data, figures and text: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
