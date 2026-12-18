# GPCR_B1_score

Compute a structure-based activation score for class B1 (secretin-family) GPCRs.

The pipeline collects every class B1 experimental structure listed in
[GPCRdb](https://gpcrdb.org/), superimposes the receptor transmembrane domain
(TMD) onto a common reference, annotates each residue with its
[Wootten generic number](https://doi.org/10.1073/pnas.1221585110), and then
compares Cα–Cα distance matrices between **active** and **inactive**
structures. The result is a set of inter-residue distances that best
discriminate the two states, the basis for the score.

Current dataset (GPCRdb export of 2026-12-11): **200 structures**, 16
receptors, 176 active (`Degree active (%) >= 50`) and 24 inactive; 157
generic positions are resolved in every structure.

## Repository layout

```text
.
├── data/
│   ├── GPCRdb_structures_full_2026-12-11.xlsx      # raw GPCRdb export (input)
│   ├── opm/6x18.pdb, 6x18_TMD.pdb                  # reference structure (GLP-1R, OPM-oriented) and its TMD
│   ├── GPCRdb_structures_*.csv                     # intermediate/final tables (see pipeline below)
│   ├── conservation_score.csv                      # per-position occupancy and conservation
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
| 02 | `02_select_GPCR_B1.ipynb` | Downloads biological assembly 1 of each PDB entry; extracts the TMD of the reference `6x18` (chain R); identifies the receptor chain by sequence identity to the reference (with manual overrides for ambiguous entries); superimposes each structure on the reference with TM-align. Adds `receptor_chain`, `seq_identity`, `TM_score`, `RMSD`, `pdb_path`. | `cif_bio_assembly1/`, `align_pdb/*_aligned.pdb`, `GPCRdb_structures_full_TM_score.csv` |
| 03 | `03_Add Uniprot.ipynb` | Retrieves the UniProt accession of the receptor chain from RCSB (filtering out fusion partners such as T4 lysozyme), the UniProt entry name, and the per-residue generic-number table (GPCRdb(B) and Wootten schemes) from the GPCRdb API. | `gn_table/<entry_name>.csv`, `GPCRdb_structures_uniprots.csv` |
| 04 | `04_map_resids_GPCR.ipynb` | Aligns each PDB receptor sequence to its UniProt sequence and writes the Wootten generic number of every residue in the B-factor column (0 = unassigned). Adds `sequence` and `seq_map`. | `align_pdb/*_map_res.pdb`, `GPCRdb_structures_uniprots_seq.csv` |
| 05 | `05_check_conservation.ipynb` | For each generic position, counts how many structures resolve it and computes conservation (frequency of the most common residue). Plots both. | `conservation_score.csv` |
| 06 | `06_compute all_distances.ipynb` | Keeps the positions resolved in all structures, computes Cα distance matrices, averages them over active and inactive structures, and selects the 100 most discriminating residue pairs (excluding pairs within ±4 positions of an already chosen pair). Ranks them by ROC AUC (ties broken by Cohen's *d*) and plots the ranking as a dumbbell chart plus the best 16 as box/strip panels. | `GPCRdb_structures_uniprots_with_distances.csv` (`dist X.YY-Z.WW` columns, `Active` flag) |

### Main output

`data/GPCRdb_structures_uniprots_with_distances.csv` contains one row per PDB
entry, with the GPCRdb metadata, receptor chain, UniProt ID, alignment
quality (`TM_score`, `RMSD`), the `Active` label and the 100 selected
distances (Å), named by Wootten numbers (e.g. `dist 3.55-6.49`).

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
