# Amide Formation Condition Recommendation System

This system analyzes acid and amine SMILES pairs and recommends the top 3 reaction conditions based on molecular features and established reaction rules.

## Features

- **Intelligent Analysis**: Analyzes molecular features of both acid and amine substrates
- **Rule-Based Recommendations**: Uses 8 comprehensive reaction rules from `Rules/amide_formation.json`
- **Substrate Classification**: Automatically classifies substrate pairs (simple, hindered, sensitive, aniline, general)
- **Scoring System**: Ranks conditions based on compatibility with substrate features
- **Multiple Input Modes**: Single pair analysis or batch CSV processing
- **Detailed Output**: Provides activation reagents, bases, solvents, temperatures, and notes

## Usage

### Quick Start (No Arguments Required)
```bash
python condition_recommendation.py
```
This automatically runs the test dataset `test_acid_amine_pairs.csv` and generates `amide_recommendations.csv`

### Single Pair Analysis
```bash
python condition_recommendation.py --acid "CC(=O)O" --amine "CCN"
```

### CSV Batch Processing
```bash
python condition_recommendation.py --csv test_acid_amine_pairs.csv --output results.csv
```

### CSV Format
Your CSV file should have the following columns:
- `acid_smiles`: SMILES string for the carboxylic acid
- `amine_smiles`: SMILES string for the amine
- `description`: Optional description for the pair

Example:
```csv
acid_smiles,amine_smiles,description
CC(=O)O,CCN,"Acetic acid + Ethylamine (simple)"
CC(C)(C)C(=O)O,Nc1ccccc1,"Pivaloyl acid + Aniline (hindered + weak nucleophile)"
```

## Reaction Rules

The system uses 8 established reaction rules:

1. **Simple Activation**: Acid chlorides for simple, unhindered substrates
2. **Racemization-Sensitive**: HATU/HBTU/HCTU for chiral or acid-sensitive substrates
3. **Cost-Effective**: DCC/DIC/EDCI for general couplings
4. **Primary Amides**: Mixed anhydrides for primary amide formation
5. **Hindered Substrates**: High-activity reagents for difficult couplings
6. **Acetylations**: Acid anhydrides for simple acetylations
7. **Green Chemistry**: Water-based micellar systems
8. **Mild Conditions**: Acyl azides for sensitive, complex substrates

## Substrate Analysis

The system analyzes:
- **Molecular Weight**: Size and complexity assessment
- **Steric Hindrance**: Evaluation of spatial constraints
- **Electronic Effects**: Electron-withdrawing/donating groups
- **Chirality**: Racemization risk assessment
- **Aromatic Character**: Aniline vs aliphatic amine classification
- **Sensitivity**: Acid-labile groups and conjugation

## Output

### Console Output
- Detailed recommendations with activation reagents, bases, solvents, and conditions
- Compatibility scores for each rule
- Substrate analysis summary

### CSV Output (when using --output)
- Complete tabular results for all pairs
- Recommendation rankings and scores
- Substrate classifications and complexity metrics

## Examples

### Simple Acetylation
```bash
python condition_recommendation.py --acid "CC(=O)O" --amine "CCN"
```
**Top Recommendation**: Acid anhydride method (Rule 6)

### Chiral Substrate
```bash
python condition_recommendation.py --acid "C[C@H](C(=O)O)N" --amine "CCN"
```
**Top Recommendation**: HATU/HBTU conditions (Rule 2)

### Hindered Aniline
```bash
python condition_recommendation.py --acid "CC(C)(C)C(=O)O" --amine "Nc1ccccc1"
```
**Top Recommendation**: High-activity reagents (Rule 5)

## Dependencies

- RDKit (molecular analysis)
- pandas (CSV processing)
- argparse (command line interface)
- Existing molecular feature calculators (`calc_feature.py`)

## Files

- `condition_recommendation.py`: Main recommendation engine
- `Rules/amide_formation.json`: Reaction rule database
- `test_acid_amine_pairs.csv`: Example test dataset
- `calc_feature.py`: Molecular feature calculation library
