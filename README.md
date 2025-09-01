# Molecular Feature Calculator

A command-line application to calculate molecular features for reactivity calculations using RDKit. Currently supports comprehensive amine feature calculations including various nitrogen-containing functional groups.

## Installation

1. Install RDKit (recommended via conda):
```bash
conda install -c conda-forge rdkit
```

Or using pip:
```bash
pip install rdkit
```

2. Install other dependencies:
```bash
pip install -r requirements.txt
```

## Usage

### Interactive Mode
Run the application in interactive mode to input SMILES strings one by one:

```bash
python calc_feature.py --interactive
```

### Command Line Mode
Calculate features for a specific SMILES string:

```bash
python calc_feature.py --smiles "CCN"
```

Save results to a file:
```bash
python calc_feature.py --smiles "CCN" --output results.json
```

## Examples

### Primary Aliphatic Amine (Ethylamine)
```bash
python calc_feature.py --smiles "CCN"
```

### Aromatic Amine (Aniline)
```bash
python calc_feature.py --smiles "c1ccc(N)cc1"
```

### Secondary Amine (Diethylamine)
```bash
python calc_feature.py --smiles "CCNCC"
```

### Tertiary Amine (Triethylamine)
```bash
python calc_feature.py --smiles "CCN(CC)CC"
```

### Amide (N-methylacetamide)
```bash
python calc_feature.py --smiles "CC(=O)NC"
```

### Sulfonyl Amide (N-methylmethanesulfonamide)
```bash
python calc_feature.py --smiles "CS(=O)(=O)NC"
```

### Imine (N-methylethylimine)
```bash
python calc_feature.py --smiles "CC=NC"
```

## Features Calculated

The application calculates the following features for nitrogen-containing molecules:

1. **degree_of_substitution** - Number of non-hydrogen substituents on nitrogen
2. **nitrogen_hybridization** - Hybridization state (sp3, sp2, sp)
3. **predicted_pKa** - Estimated basic pKa value
4. **nucleophilicity_parameter** - Nucleophilicity estimate
5. **electron_withdrawing_substituent_count** - Count of EWG substituents
6. **electron_donating_substituent_count** - Count of EDG substituents
7. **steric_bulk** - Molecular weight as steric proxy
8. **buried_volume_percent** - Molecular volume estimate
9. **num_aromatic_connections** - Aromatic carbons connected to nitrogen
10. **num_heteroatom_substituents** - Non-C, non-H atoms connected to nitrogen
11. **num_halogen_substituents** - Halogen count in molecule
12. **hydrogen_bond_donors** - H-bond donor count
13. **hydrogen_bond_acceptors** - H-bond acceptor count
14. **polar_surface_area** - Topological polar surface area
15. **class** - Classification of nitrogen functionality

## Nitrogen Compound Classification

The application can classify nitrogen-containing compounds into the following categories:

- **aliphatic amine** - Nitrogen connected only to sp3 carbons and hydrogens
- **aromatic amine** - Nitrogen connected to aromatic carbons
- **amide** - Nitrogen connected to carbonyl carbon (C=O)
- **sulfonyl amide** - Nitrogen connected to sulfonyl group (S=O)
- **imine** - Nitrogen double-bonded to carbon (N=C)
- **others** - Other nitrogen-containing functionalities

## Output Format

The application outputs results in JSON format:

```json
{
  "smiles": "CCN",
  "molecule_type": "amine",
  "features": {
    "degree_of_substitution": 1,
    "nitrogen_hybridization": "sp3",
    "predicted_pKa": 10.5,
    "nucleophilicity_parameter": 10.45,
    "class": "aliphatic amine",
    ...
  }
}
```

## Error Handling

- Invalid SMILES strings will raise an error
- Non-nitrogen-containing molecules will be rejected
- Missing RDKit installation will show installation instructions
