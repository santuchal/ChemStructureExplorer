# ChemStructure Explorer

ChemStructure Explorer is a Streamlit application for transparent molecular structure exploration with RDKit. It accepts either a valid SMILES string or a molecular formula resolved through PubChem, then reports molecular identity, 2D and 3D structures, descriptors, rule-based drug-likeness filters, structural alerts, and downloadable reports.

Version: `1.0.3`

Developer: Santu Chall <santuchal@gmail.com>

## Scientific Limitations

A molecular formula does not uniquely define a structure. `C2H6O`, for example, can represent ethanol or dimethyl ether. This application never creates an arbitrary molecule directly from a formula. Formula inputs are validated, searched through PubChem PUG REST, displayed as candidate structures, and only the user-selected candidate is calculated.

Generated 3D conformers are computational ETKDGv3 and force-field models. They are not experimental structures and should not be described as validated bioactive conformations. Drug-likeness filters and structural alerts are heuristic screening flags, not evidence of efficacy, safety, permeability, toxicity, or clinical suitability.

## Installation With Conda

```bash
conda create -n chemstructure python=3.11
conda activate chemstructure
conda install -c conda-forge rdkit=2026.03.3 streamlit pandas numpy requests pillow pytest
pip install py3Dmol
```

Or create the environment directly:

```bash
conda env create -f environment.yml
conda activate chemstructure
```

## Installation With Pip

Pip installation is feasible on platforms where RDKit wheels are available:

```bash
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

The project targets RDKit `2026.3.3` as requested and Streamlit `1.59.x`. PyPI listed Streamlit `1.59.2` as the latest release checked during project creation.

## Launch

```bash
streamlit run app.py
```

## Usage Examples

SMILES examples:

```text
CCO
CC(=O)OC1=CC=CC=C1C(=O)O
Cn1c(=O)c2c(ncn2C)n(C)c1=O
CC(C)CC1=CC=C(C=C1)C(C)C(=O)O
C[C@H](O)C(=O)O
CC[NH+](CC)CC.[Cl-]
```

Formula examples:

```text
C2H6O
C8H10N4O2
C13H18O2
C9H8O4
```

## PubChem Formula Workflow

1. The formula string is checked for valid element symbols and atom counts.
2. The app warns that formulas can have multiple structural isomers.
3. PubChem PUG REST `fastformula` is queried with a timeout, retries, status checks, and a result limit.
4. Candidates are shown with compound name, CID, canonical SMILES, isomeric SMILES, molecular weight, and formula.
5. Descriptors and structures are calculated only after the user selects a candidate.
6. PubChem failures are shown as user-facing errors; no fallback structure is invented.

## Property Groups

Molecular Identity includes canonical SMILES, isomeric SMILES, formula, exact and average molecular weight, InChI, InChIKey, charge, atom counts, heteroatoms, and carbon atoms.

Lipophilicity and Polarity includes Crippen logP, molar refractivity, topological polar surface area, and Labute approximate surface area.

Hydrogen Bonding includes RDKit donor and acceptor counts.

Flexibility and Rings includes rotatable bonds, ring classes, ring systems, and fraction of sp3 carbons.

Structural Complexity includes Bertz complexity, Balaban J, Hall-Kier alpha, kappa indices, chi connectivity indices, stereocentre counts, bridgehead atoms, and spiro atoms.

Additional Descriptors include valence/radical electrons, heavy-atom molecular weight, Gasteiger charge summaries, and EState descriptors where available.

## 3D Conformer Generation

The app adds explicit hydrogens, uses RDKit ETKDGv3 with a reproducible seed, embeds the requested conformers, optimizes with MMFF94 where parameters exist, falls back to UFF when needed, calculates conformer energies, and selects the lowest-energy successfully optimized conformer. The 3D view uses py3Dmol with stick, ball-and-stick, and space-filling controls.

## Drug-Likeness Filters

The Drug-Likeness tab reports Lipinski Rule of Five, Veber, Ghose, Egan, and Muegge criteria. Each criterion is shown separately with the calculated value and accepted range. These filters are property heuristics only.

## Structural Alerts

The Structural Alerts tab uses RDKit FilterCatalog entries for PAINS, BRENK, NIH, and ZINC where supported. Alerts include catalogue, name, number of matches, matching atom indices, and highlighted 2D structures. Alerts are screening flags, not proof of toxicity or assay interference.

## Downloads

Exports include:

- All calculated properties as CSV and JSON
- Molecule summary as TXT
- Standardized SDF and MOL
- 2D structure as PNG and SVG
- 3D conformer as SDF, PDB, and XYZ

Exports include metadata: original input, input type, original and standardized SMILES, RDKit version, app version, timestamp, force field, conformer settings, and warnings.


## Troubleshooting

If formula search fails, check internet connectivity and PubChem availability. The rest of the app remains local.

If MMFF94 is unavailable for a molecule, the conformer generator reports the fallback and uses UFF.

If 3D embedding fails, reduce molecule size, lower conformer count, or inspect the input for salts, mixtures, unsupported atoms, or malformed valence.

If RDKit installation fails with pip, use the Conda installation route from `conda-forge`.

