# GPCR_B1_score
Compute Score for GPCR class B1 receptors


## 1 Get pdb IDs from GPCRdb

1. Go to [GPCRdb](https://gpcrdb.org/)
2. Go in the GPCRdb Menu, and select "Structures/Structures".
3. In Classification/Class, select "B1".
4. Export Excel -> Full Table

```bash
mkdir data
mv mv ~/Downloads/GPCRdb_structures_full_2026-12-11.xlsx ./data/
```


## 2 Create environment

```bash
conda create -n gpcr_b1_score python=3.13
conda activate gpcr_b1_score
pip install -r requirements.txt 
```

Install the last git version of pdb_cpp.
