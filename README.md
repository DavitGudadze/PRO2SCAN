# PRO2SCAN

**PRO2SCAN** (PROtein pOcket 2-pass SCoreANalysis) is a pure-Python tool for predicting small-molecule binding pockets on protein structures. Given a PDB file, it outputs a ranked list of binding sites with thermodynamic scoring, visualisation scripts for PyMOL and Chimera, and optional JSON output.

PRO2SCAN is designed as a fast, exploratory tool. It broadly marks plausible pockets — findings should be treated as a starting point for further validation, not as a final prediction.

*PYT + SBI Final Project — Universitat Pompeu Fabra*

---

## Table of Contents

- [Overview](#overview)
- [Algorithm](#algorithm)
- [Protein Classes](#protein-classes)
- [Benchmark Results](#benchmark-results)
- [Installation](#installation)
- [Usage](#usage)
- [Command-Line Flags](#command-line-flags)
- [Output Files](#output-files)
- [Visualisation](#visualisation)
- [Ghost Ligand Probe](#ghost-ligand-probe)
- [Known Limitations](#known-limitations)
- [Repository Layout](#repository-layout)

---

## Overview

PRO2SCAN reads a standard PDB file and identifies where a small-molecule ligand is most likely to bind. It requires no external dependencies beyond the Python 3.8+ standard library — no NumPy, no SciPy, no compiled extensions.

The tool was validated on three independent benchmark sets. Despite limited testing, it achieved accuracy similar to published geometry-based tools. This is not surprising: the method combines several well-established thermodynamic and geometry approaches from the literature. The combination is novel, but the underlying mathematics is not.

---

## Algorithm

The pipeline runs in two passes.

### Pass 1 — Thermodynamic Ray Scan

1. **PDB parsing** — one CB atom per residue (CA fallback for GLY). Reads REMARK 2 resolution and EXPDTA experiment type to auto-tune parameters. Crystallographic waters (HOH/WAT) are also parsed.
2. **Protein classification** — assigns one of seven classes (A–F, M) and sets adaptive flood-fill and scoring parameters accordingly.
3. **ΔG scoring** — computes a thermodynamic score per residue:
   - Lennard-Jones 12-6 van der Waals
   - Coulomb electrostatics (distance-dependent dielectric, pH 7.4 charges)
   - Kyte-Doolittle hydrophobic desolvation
   - Side-chain conformational entropy penalty
   - H-bond bonus for polar contacts at 2.5–3.5 Å
4. **Ray firing** — 200 Fibonacci-sphere rays per chain from the hydrophobic core centroid, plus 50 reverse rays from surface residues to catch protein–protein interface grooves.
5. **Peak detection** — 1D moving-average smoothing followed by local maximum detection on the projected ΔG signal.

### Pass 2 — Geometric Flood-Fill Validation

6. **BFS flood-fill** — starting from the peak CB atom, a 1 Å probe walks outward through void space in 26 directions. Accepts pockets that connect to solvent with sufficient enclosed volume.
7. **B-factor gate** — rejects pockets whose lining has an average B-factor outside the protein's Goldilocks zone (too rigid = sealed void, too disordered = entropic trap).
8. **Lipid belt filter** — membrane proteins (class M) require ≥15 % polar residues in the lining to distinguish functional channels from hydrophobic TM structural packing.
9. **Symmetry deduplication** — homomeric chain duplicates are removed by comparing (chain, resnum) signatures of the top-10 lining residues. Pairs with >60 % Jaccard overlap are considered the same site.
10. **Dynamic volume drop-off** — pockets below 45 % of the highest-scoring pocket's volume are discarded. The top pocket is always preserved.
11. **Ghost ligand probe** — a 1.4 Å sphere rolls from the peak CB through the flood-filled void to measure egress channel width.
12. **Export** — Generates a comprehensive PyMOL script (void clouds, labelled sticks, coloured surfaces), a simplified Chimera script (peak energy residues), and an optional JSON data file.
      Note: For a more comprehensive visualization—including volumetric void clouds—we highly recommend using the PyMOL script, as the Chimera output provides a much simpler view. 
---

## Protein Classes

PRO2SCAN auto-detects the protein type from sequence composition and applies class-specific flood-fill parameters. Detection runs in priority order: M → D → B → E → F → C → A.

| Class | Description | Detection criterion |
|-------|-------------|---------------------|
| M | Membrane protein | ≥3 distinct KD sliding-window hot regions (KD > 1.8) |
| D | Large multimer | >4 chains or >1500 residues |
| B | Disulfide-rich enzyme | >2 CYS–CYS pairs within 5.5 Å |
| E | NTP-binding / kinase | Walker-A GxGxxG motif detected |
| F | Heteromeric complex (PPI groove) | ≥2 chains with asymmetric composition |
| C | Symmetric homodimer / homotrimer | ≥2 chains, all chains in one composition group |
| A | Default monomer | Everything else |

---

## Benchmark Results

| Benchmark set | Proteins | Found | Top-1 accuracy |
|---------------|----------|-------|----------------|
| 29-protein curated set | 29 | 29/29 (100 %) | 24/29 (83 %) |
| Astex Diverse Set | 84 | 64/84 parseable (100 % of parseable) | 52/64 (81 %) |
| scPDB random-1262 | 793 | 752/793 (95 %) | 606/793 (76 %) |
| Astex ligand overlap (3D) | 67 | 57/67 (85 %) | — |

Overall top-1 accuracy ranges from 76 % to 83 % depending on the benchmark. A prediction counts as a pass if the predicted pocket overlaps at least partially with the validated site.

---

## Installation

No installation is required. PRO2SCAN has zero external dependencies.

```bash
# Requires Python 3.8 or newer
python3 --version

# Clone or download the repository, then run directly from the project root
python3 pro2scan.py protein.pdb
```

---

## Usage

Run from the project root folder (the directory containing `pro2scan.py`). The `core/`, `engine/`, and `utils/` subdirectories must be present alongside it.

### Basic run

```bash
python3 pro2scan.py protein.pdb
```

Results are written to `<protein>_results/` by default.

### All outputs including JSON

```bash
python3 pro2scan.py protein.pdb --json
```

### Report up to 3 pockets

```bash
python3 pro2scan.py protein.pdb --top 3
```

### Limit to 2 deep pockets maximum

```bash
python3 pro2scan.py protein.pdb --top 3 --top-deep 2
```

Note: `--top-deep` is capped by `--top`. Setting `--top-deep 2` without also setting `--top 2` or higher has no effect.

### Skip visualisation scripts (faster)

```bash
python3 pro2scan.py protein.pdb --no-pymol --no-chimera
```

### Write outputs to a custom directory

```bash
python3 pro2scan.py protein.pdb --outdir /path/to/myresults
```

### Interactive parameter tuning

```bash
python3 pro2scan.py protein.pdb --interactive
```

---

## Command-Line Flags

| Flag | Default | Description |
|------|---------|-------------|
| `--json` | off | Write machine-readable JSON output |
| `--no-pymol` | off | Skip PyMOL script generation |
| `--no-chimera` | off | Skip Chimera script generation |
| `--interactive` | off | Ask 7 yes/no questions to tune parameters |
| `--top N` | 1 | Maximum number of pockets to report |
| `--top-deep N` | same as `--top` | Maximum deep/medium pockets (capped by `--top`) |
| `--rays N` | 200 | Fibonacci rays per chain |
| `--ray-width A` | auto | Manual cone width in Å (default: auto-scaled per chain) |
| `--cutoff A` | 10.0 | Neighbour cutoff for ΔG scoring in Å |
| `--outdir DIR` | `<stem>_results/` | Output directory (created automatically if absent) |
| `--high-res` | off | Force high-res mode: disables B-factor penalty and sets dG gate to 0.0 (effectively off). Auto-detected from REMARK 2; use this flag if the PDB header is missing |
| `--dg-gate X` | -1.5 | Thermodynamic acceptance cutoff in kcal/mol |
| `--b-weight X` | 1.0 | B-factor penalty multiplier (0.0 = disabled) |
| `--alpha X` | 1.0 | Weight for ΔG_vdw term |
| `--beta X` | 1.0 | Weight for ΔG_elec term |
| `--gamma X` | 1.0 | Weight for ΔG_desolv term |

---

## Output Files

All files are written to `<stem>_results/` by default (configurable with `--outdir`).

| File | Description |
|------|-------------|
| `protein_pro2scan.txt` | Full text report: ranked pockets, lining residues, ΔG breakdown |
| `protein_pockets.pml` | PyMOL script with void cloud, labelled sticks, coloured surface |
| `protein_pockets.cmd` | UCSF Chimera 1.x command script |
| `protein_pro2scan.json` | Machine-readable JSON (requires `--json`) |

---

## Visualisation
By default, visualization scripts are saved in the `<protein>_results/` directory alongside a copy of your input PDB. You should navigate into this folder to run them.
### PyMOL

The PyMOL script provides a comprehensive view, including volumetric void clouds for the predicted pocket, labelled residue sticks, and a coloured molecular surface.

```
cd 1YCR_results/
@1YCR_pockets.pml
scene deep_pocket, recall
scene whole_protein, recall
```

### Chimera

```
cd 1YCR_results/
open 1YCR_pockets.cmd
```

---

## Ghost Ligand Probe

The ghost ligand probe runs automatically on every confirmed pocket. A 1.4 Å spherical probe rolls from the peak CB through void space using a repulsion gradient. It reports egress, path length, and channel width (clearance from probe edge to nearest wall atom).

| Label | Meaning |
|-------|---------|
| `open` | Egress found, clearance ≥ 0.5 Å — ligand can enter freely |
| `narrow` | Egress found, clearance < 0.5 Å — tight fit |
| `cryptic` | No egress detected — closed or cryptic cavity |

Example output in the text report:

```
Ghost ligand: ✓ open channel  path=19.2Å  width=1.6Å
```

JSON output (with `--json`):

```json
"ghost_ligand": {
  "egress": true,
  "path_A": 19.2,
  "channel_A": 1.6,
  "accessible": true,
  "label": "open"
}
```

---

## Known Limitations

- **CB-only representation** — one atom per residue. Side-chain geometry is not modelled; the peak residue is the hydrophobic anchor of the pocket, not necessarily the catalytic centre.
- **Static structure** — cryptic pockets that open only upon ligand binding or conformational change are not predicted. The ghost ligand probe flags these as `cryptic`.
- **Performance** — `compute_scores` has an O(n²) pairwise component. Proteins larger than 1500 residues take approximately 15 seconds on a modern laptop.
- **No cofactors** — heteroatom cofactors (metals, heme, ATP) are ignored during scoring. Crystallographic waters are included in pocket quality scoring.

---

## Repository Layout

```
pro2scan/
│
├── pro2scan.py              # Main CLI entry point and pipeline orchestrator
│
├── core/                    # Data structures and static configuration
│   ├── constants.py         # All thermodynamic and structural constants
│   └── models.py            # Residue class (dict subclass)
│
├── engine/                  # Core algorithms and physics
│   ├── cavity.py            # BFS flood-fill, ghost ligand probe
│   ├── protein_classification.py  # Protein class detection and adaptive parameters
│   ├── scoring.py           # ΔG scoring and pocket quality
│   └── spatial.py           # Spatial hashing, ray casting, geometry baseline
│
└── utils/                   # Helpers and I/O
    ├── io_utils.py          # PDB parsing, text/PyMOL/Chimera/JSON output
    └── math_utils.py        # Pure 3D geometry (distance, centroid, Fibonacci sphere)
```
