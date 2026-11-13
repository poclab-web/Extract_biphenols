# Extract_biphenols

This repository provides instructions for running the Python scripts used in the **Chemical Space Analysis** described in the research paper *“Phenolic Compound Dimerization: A Simple Strategy for Enhancing the Ferroptosis-Inhibitory Activity of Phenolic RTAs.”*

## Requirements

Install the required Python packages using:

```bash
pip install -r requirements.txt
```

Run the following commands from the repository's root directory.

## 1. ChEMBL Set

Extract phenolic homodimers from the SDF files stored in the `ChEMBL/` directory:

```bash
python ck_phenol_biphenol.py "ChEMBL" 2
```

The extracted compounds and their associated information are saved to:

```text
ChEMBL/biphenol_list.csv
```

**Note:** The SDF files obtained from ChEMBL are not included in this repository because of their large file sizes.

## 2. Synthesized Set

### Step 1: Extract reaction data from SciFinder RDF files

Extract reaction data for *ortho–ortho* (o–o) and *para–para* (p–p) coupling from the RDF files stored in the respective subdirectories of `RDF_from_SciFinder/`:

```bash
python rdf_analyze.py RDF_from_SciFinder/o-o o-o
python rdf_analyze.py RDF_from_SciFinder/p-p p-p
```

The extracted reaction data are saved to:

```text
Synthesized/Reaction_o-o_coupling.csv
Synthesized/Reaction_p-p_coupling.csv
```

### Step 2: Identify phenolic homodimers synthesized by oxidative homocoupling

Use the extracted reaction data to identify phenolic homodimers synthesized via oxidative homocoupling:

```bash
python ck_biphenol_synthesized.py Synthesized/Reaction_o-o_coupling.csv Synthesized/Reaction_p-p_coupling.csv
```

The results are saved to:

```text
Synthesized/biphenol_list.csv
```

## 3. Generated Set

### Step 1: Extract compounds containing a phenolic scaffold

Extract compounds containing a phenolic scaffold from the SDF files stored in `TCI/`:

```bash
python ck_phenol_biphenol.py "TCI" 1
```

The extracted compounds are saved to:

```text
TCI/phenols_list.csv
```

### Step 2: Virtually generate phenolic homodimers

Generate phenolic homodimers *in silico* according to the predefined structural rules:

```bash
python generate_biphenol.py "TCI/phenols_list.csv"
```

The generated structures and their associated information are saved to:

```text
TCI/biphenols_generated_from_monomers.csv
```
