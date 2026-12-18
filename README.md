# GPCR_B1_score

Compute a structure-based activation score for class B1 (secretin-family) GPCRs.

The pipeline collects every class B1 experimental structure listed in
[GPCRdb](https://gpcrdb.org/), superimposes the receptor transmembrane domain
(TMD) onto a common reference, annotates each residue with its
[Wootten generic number](https://doi.org/10.1073/pnas.1221585110), and then
compares Cα–Cα distance matrices between **active** and **inactive**
structures. The result is a set of inter-residue distances that best
discriminate the two states, the basis for the score.

Current dataset (GPCRdb export of 2026-12-11, plus 5 entries added by notebook
01b): **205 structures**, 16 receptors, 181 active (`Degree active (%) >= 50`) and 24 inactive; 170
generic positions are resolved in every structure.

## Repository layout

```text
.
├── data/
│   ├── GPCRdb_structures_full_2026-12-11.xlsx      # raw GPCRdb export (input)
│   ├── opm/6x18.pdb, 6x18_TMD.pdb                  # reference structure (GLP-1R, OPM-oriented) and its TMD
│   ├── GPCRdb_structures_*.csv                     # intermediate/final tables (see pipeline below)
│   ├── conservation_score.csv                      # per-position occupancy and conservation
│   ├── pymol/activation_switches.pml               # PyMOL session: states + microswitches (from 06)
│   ├── cif_bio_assembly1/   (git-ignored)          # downloaded RCSB biological assemblies
│   ├── align_pdb/           (git-ignored)          # aligned structures, *_aligned.pdb and *_map_res.pdb
│   └── gn_table/            (git-ignored)          # per-receptor generic-number tables from GPCRdb
├── notebooks/
│   ├── 01_clean_databse.ipynb
│   ├── 02_select_GPCR_B1.ipynb
│   ├── 03_Add Uniprot.ipynb
│   ├── 04_map_resids_GPCR.ipynb
│   ├── 05_check_conservation.ipynb
│   ├── 06_compute all_distances.ipynb
│   └── pdb_tools.py                                # helpers: RCSB download/metadata, TM-align, sequence identity
├── requirements.txt
└── LICENSE
```

## Installation

```bash
conda create -n gpcr_b1_score python=3.13
conda activate gpcr_b1_score
pip install -r requirements.txt
```

The notebooks rely on recent features of [pdb_cpp](https://github.com/samuelmurail/pdb_cpp)
(TM-align with transform, RCSB download). If the released version is missing
something, install the latest git version:

```bash
pip install git+https://github.com/samuelmurail/pdb_cpp.git
```

## Getting the input data

The GPCRdb export is already in `data/`. To refresh it:

1. Go to [GPCRdb](https://gpcrdb.org/).
2. In the menu, open **Structures → Structures**.
3. Under **Classification / Class**, select **B1**.
4. Click **Export Excel → Full Table**.

```bash
mv ~/Downloads/GPCRdb_structures_full_<date>.xlsx ./data/
```

Then update the file name read in `01_clean_databse.ipynb`.

## Pipeline

Run the notebooks in order from the `notebooks/` directory (paths are
relative, e.g. `../data/`). Notebooks 02 and 03 need internet access (RCSB,
UniProt and GPCRdb APIs).

| # | Notebook | What it does | Output |
| --- | --- | --- | --- |
| 01 | `01_clean_databse.ipynb` | Flattens the two-row Excel header of the GPCRdb export. | `GPCRdb_structures_full.csv` |
| 01b | `01b_add_missing_structures.ipynb` | **Temporary.** Adds class B1 entries released too late for the GPCRdb export, with metadata from the RCSB API (currently the five PTH1R constitutively active mutants 22QR/22QX/22RA/22RE/22RF). Run after 01; re-running 01 overwrites it. | appends to `GPCRdb_structures_full.csv` |
| 02 | `02_select_GPCR_B1.ipynb` | Downloads biological assembly 1 of each PDB entry; extracts the TMD of the reference `6x18` (chain R); identifies the receptor chain by sequence identity to the reference TMD (normalised by the reference length, so a short chain cannot outscore a full receptor); superimposes each structure on the reference **TMD** with TM-align — fitting the whole chain would trade TMD accuracy for ECD overlap (median TM-score 0.94 vs 0.62). Adds `receptor_chain`, `seq_identity`, `TM_score`, `RMSD`, `pdb_path`. | `cif_bio_assembly1/`, `align_pdb/*_aligned.pdb`, `GPCRdb_structures_full_TM_score.csv` |
| 03 | `03_Add Uniprot.ipynb` | Retrieves the UniProt accession of the receptor chain from RCSB (filtering out fusion partners such as T4 lysozyme), the UniProt entry name, and the per-residue generic-number table (GPCRdb(B) and Wootten schemes) from the GPCRdb API. | `gn_table/<entry_name>.csv`, `GPCRdb_structures_uniprots.csv` |
| 04 | `04_map_resids_GPCR.ipynb` | Maps each receptor residue to its UniProt position via author numbering (the offset is estimated from a global alignment, which alone slips by one residue around engineered mutations) and writes the Wootten generic number of every residue in the B-factor column (0 = unassigned). Adds `sequence` and `seq_map`. | `align_pdb/*_map_res.pdb`, `GPCRdb_structures_uniprots_seq.csv` |
| 05 | `05_check_conservation.ipynb` | For each generic position, counts how many structures resolve it and computes conservation (frequency of the most common residue). Plots both. | `conservation_score.csv` |
| 06 | `06_compute all_distances.ipynb` | Keeps the positions resolved in all structures, computes Cα distance matrices, averages them over active and inactive structures, and selects the 100 most discriminating residue pairs (excluding pairs within ±4 generic-number positions of an already chosen pair on the same helix, and pairs whose values across structures correlate at |r| > 0.95 with one already chosen). Ranks them by ROC AUC (ties broken by Cohen's *d*) and plots the ranking as a dumbbell chart plus the best 16 as box/strip panels. | `GPCRdb_structures_uniprots_with_distances.csv` (`dist X.YY-Z.WW` columns, `Active` flag) |
| — | *validation section* | Re-scores the same distances against a label independent of geometry (transducer bound yes/no), since GPCRdb's `Degree active (%)` is itself computed from intracellular Cα–Cα distances. | — |

### Main output

`data/GPCRdb_structures_uniprots_with_distances.csv` contains one row per PDB
entry, with the GPCRdb metadata, receptor chain, UniProt ID, alignment
quality (`TM_score`, `RMSD`), the `Active` label and the 100 selected
distances (Å), named by Wootten numbers (e.g. `dist 3.55-6.49`).

### 3D view

Notebook 06 writes `data/pymol/activation_switches.pml`, a PyMOL session that loads
representative structures in different activation states — all already superimposed —
and marks up the class B1 activation machinery:

```bash
pymol data/pymol/activation_switches.pml
```

Each state keeps its own colour, so a microswitch residue appears once per state and
the motion is visible directly. Side chains are shown for the PxxG kink (6.47, 6.50),
the HETX network (2.50, 3.50, 6.42, 7.57), the central polar network (2.60, 3.43,
6.52, 7.49) and the conserved anchors (2.46, 3.46, 7.50). Scenes `F1`–`F6` jump
between overview, each motif, and the top activation distances (red where the distance
shortens on activation, blue where it lengthens). Named selections: `receptors`,
`tmd`, `switches`, `sw_PxxG`, `sw_HETX`, `sw_central`, `sw_anchor`.

### Using the mapped structures

In `align_pdb/<pdb>_map_res.pdb` the B-factor holds the Wootten number, so
generic positions can be selected directly with pdb_cpp:

```python
import pdb_cpp
coor = pdb_cpp.Coor("data/align_pdb/6x18_map_res.pdb")
ca = coor.select_atoms("chain R and name CA and beta 3.55 6.49")
```

## License

See [LICENSE](LICENSE).
