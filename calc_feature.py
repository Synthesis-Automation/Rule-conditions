#!/usr/bin/env python3
"""
Molecular Feature Calculator for Reactivity Calculations
Command-line application to calculate molecular features using RDKit.
Supports: Amines, Carboxylic Acids, and Aryl Halides.
"""

import json
import sys
import argparse
from typing import Dict, Any, Optional

try:
    from rdkit import Chem
    from rdkit.Chem import Descriptors, Crippen, rdMolDescriptors, rdPartialCharges
    from rdkit.Chem.rdMolDescriptors import CalcTPSA
    from rdkit.Chem.Fragments import fr_NH2, fr_NH1, fr_NH0
    from rdkit.Chem.Descriptors import NumHDonors, NumHAcceptors
except ImportError:
    print("Error: RDKit is not installed. Please install it using:")
    print("conda install -c conda-forge rdkit")
    print("or")
    print("pip install rdkit")
    sys.exit(1)

features_template = {
  "global_features": {
    "molecular_weight": None,
    "logP": None,
    "TPSA": None,
    "num_rotatable_bonds": None,
    "num_aromatic_rings": None,
    "num_hydrogen_bond_donors": None,
    "num_hydrogen_bond_acceptors": None
  },

  "carboxylic_acid": {
    "derivative_class": None,
    "carbonyl_carbon_charge": None,
    "heteroatom_charge": None,
    "leaving_group_identity": None,
    "predicted_pKa": None,
    "electron_withdrawing_substituent_count": None,
    "electron_donating_substituent_count": None,
    "substituent_hammett_sum": None,
    "steric_bulk": None,
    "buried_volume_percent": None,
    "local_polar_surface_area": None,
    "num_adjacent_sp2_atoms": None,
    "conjugation_flag": None,
    "acid_alpha_chiral": None
  },

  "amine": {
    "note": "class examples: aliphatic amine, aromatic amine, heteroaryl amine, sulfonamide, amide, imine, others",
    "degree_of_substitution": None,
    "nitrogen_hybridization": None,
    "predicted_pKa": None,
    "nucleophilicity_parameter": None,
    "electron_withdrawing_substituent_count": None,
    "electron_donating_substituent_count": None,
    "steric_bulk": None,
    "buried_volume_percent": None,
    "num_aromatic_connections": None,
    "num_heteroatom_substituents": None,
    "num_halogen_substituents": None,
    "hydrogen_bond_donors": None,
    "hydrogen_bond_acceptors": None,
    "polar_surface_area": None,
    "class": None
  },

  "aryl_halide": {
    "halogen_identity": None,
    "halogen_bond_strength_proxy": None,
    "electron_withdrawing_substituent_count": None,
    "electron_donating_substituent_count": None,
    "substituent_positions": None,
    "reduction_potential_proxy": None,
    "ortho_substituent_count": None,
    "para_substituent_count": None,
    "meta_substituent_count": None,
    "heteroaromatic_flag": None,
    "number_of_heteroatoms_in_ring": None,
    "steric_bulk_near_halogen": None,
    "predicted_LUMO_energy": None,
    "aromatic_ring_count": None,
    "topological_distance_matrix": None
  },

  "organo_boron": {
    "species_type": None,
    "carbon_type_sp2_or_sp3": None,
    "electron_withdrawing_substituent_count": None,
    "electron_donating_substituent_count": None,
    "ortho_substituent_count": None,
    "steric_bulk_R_group": None,
    "predicted_pKa": None,
    "lewis_acidity_scale": None,
    "boron_ligand_identity": None,
    "stability_flag": None
  },

  "alcohol": {
    "degree_of_alcohol": None,
    "benzylic_allylic_flag": None,
    "phenol_flag": None,
    "steric_hindrance_beta_branching": None,
    "adjacent_functional_group_flags": None,
    "alpha_chirality": None
  },

  "aldehyde": {
    "aromatic_flag": None,
    "conjugation_flag": None,
    "alpha_hydrogen_count": None,
    "steric_bulk_R_group": None,
    "carbonyl_carbon_charge": None,
    "enolizable_flag": None
  },

  "ketone": {
    "ketone_type": None,
    "conjugation_flag": None,
    "largest_substituent_bulk": None,
    "smallest_substituent_bulk": None,
    "alpha_hydrogen_count": None,
    "carbonyl_carbon_charge": None,
    "enolizable_flag": None
  }
}



class CarboxylicAcidFeatureCalculator:
    """Calculator for carboxylic acid molecular features."""
    
    def __init__(self):
        # Use the global features template for carboxylic acid
        self.features_template = features_template["carboxylic_acid"].copy()
    
    def is_carboxylic_acid(self, mol: Chem.Mol) -> bool:
        """Check if molecule contains carboxylic acid functionality."""
        patterns = [
            "[CX3](=O)[OX2H1]",  # Carboxylic acid COOH
            "[CX3](=O)[OX1-]",   # Carboxylate anion COO-
        ]
        
        for pattern in patterns:
            if mol.HasSubstructMatch(Chem.MolFromSmarts(pattern)):
                return True
        return False
    
    def get_carboxylic_carbons(self, mol: Chem.Mol) -> list:
        """Get all carboxylic acid carbon atoms in the molecule."""
        patterns = [
            "[CX3](=O)[OX2H1]",  # Carboxylic acid
            "[CX3](=O)[OX1-]",   # Carboxylate
        ]
        
        matches = []
        for pattern in patterns:
            pattern_matches = mol.GetSubstructMatches(Chem.MolFromSmarts(pattern))
            matches.extend(pattern_matches)
        
        # Remove duplicates
        seen = set()
        unique_matches = []
        for match in matches:
            if match not in seen:
                seen.add(match)
                unique_matches.append(match)
        
        return unique_matches
    
    def classify_derivative_class(self, mol: Chem.Mol) -> str:
        """Classify the derivative class of carboxylic acid."""
        # Check for specific functional group patterns
        if mol.HasSubstructMatch(Chem.MolFromSmarts("[CX3](=O)[OX2][CX4]")):
            return "ester"
        elif mol.HasSubstructMatch(Chem.MolFromSmarts("[CX3](=O)[NX3]")):
            return "amide"
        elif mol.HasSubstructMatch(Chem.MolFromSmarts("[CX3](=O)[OX2H1]")):
            return "carboxylic_acid"
        elif mol.HasSubstructMatch(Chem.MolFromSmarts("[CX3](=O)[OX1-]")):
            return "carboxylate"
        elif mol.HasSubstructMatch(Chem.MolFromSmarts("[CX3](=O)[Cl,Br,I]")):
            return "acyl_halide"
        else:
            return "other"
    
    def calculate_carbonyl_carbon_charge(self, mol: Chem.Mol) -> float:
        """Calculate partial charge on carbonyl carbon (simplified)."""
        # Simplified approach - real calculation would use quantum methods
        carboxylic_carbons = self.get_carboxylic_carbons(mol)
        if not carboxylic_carbons:
            return 0.0
        
        # Estimate based on substituents (more EWG = more positive)
        ewg_count, _ = self.calculate_ewg_edg_count(mol)
        base_charge = 0.4  # Typical partial positive charge on carbonyl carbon
        return base_charge + (ewg_count * 0.05)
    
    def calculate_heteroatom_charge(self, mol: Chem.Mol) -> float:
        """Calculate charge on heteroatom (oxygen in COOH)."""
        # Simplified - oxygen in COOH typically has partial negative charge
        return -0.4
    
    def identify_leaving_group(self, mol: Chem.Mol) -> str:
        """Identify the leaving group attached to carbonyl."""
        if mol.HasSubstructMatch(Chem.MolFromSmarts("[CX3](=O)[OX2H1]")):
            return "hydroxyl"
        elif mol.HasSubstructMatch(Chem.MolFromSmarts("[CX3](=O)[OX1-]")):
            return "oxide"
        elif mol.HasSubstructMatch(Chem.MolFromSmarts("[CX3](=O)[OX2][CX4]")):
            return "alkoxy"
        elif mol.HasSubstructMatch(Chem.MolFromSmarts("[CX3](=O)[NX3]")):
            return "amino"
        elif mol.HasSubstructMatch(Chem.MolFromSmarts("[CX3](=O)[Cl]")):
            return "chloride"
        else:
            return "other"
    
    def calculate_pka_estimate(self, mol: Chem.Mol) -> float:
        """Estimate pKa for carboxylic acid."""
        base_pka = 4.2  # Typical carboxylic acid pKa
        
        # Adjust for electron withdrawing/donating groups
        ewg_count, edg_count = self.calculate_ewg_edg_count(mol)
        ewg_adjustment = -0.5 * ewg_count  # EWG lowers pKa (more acidic)
        edg_adjustment = 0.3 * edg_count   # EDG raises pKa (less acidic)
        
        # Adjust for aromatic vs aliphatic
        carboxylic_carbons = self.get_carboxylic_carbons(mol)
        if carboxylic_carbons:
            c_idx = carboxylic_carbons[0][0]
            carbon = mol.GetAtomWithIdx(c_idx)
            
            # Check if connected to aromatic carbon
            aromatic_connected = any(neighbor.GetIsAromatic() for neighbor in carbon.GetNeighbors()
                                   if neighbor.GetAtomicNum() == 6)
            if aromatic_connected:
                aromatic_adjustment = -0.3  # Aromatic acids slightly more acidic
            else:
                aromatic_adjustment = 0.0
        else:
            aromatic_adjustment = 0.0
        
        return base_pka + ewg_adjustment + edg_adjustment + aromatic_adjustment
    
    def calculate_ewg_edg_count(self, mol: Chem.Mol) -> tuple:
        """Calculate electron withdrawing and donating group counts."""
        # Electron withdrawing groups
        ewg_patterns = [
            "[CX3](=O)",  # Carbonyl
            "[NX3+]",     # Quaternary nitrogen
            "[SX4](=O)(=O)",  # Sulfonyl
            "[c]:[n]",    # Pyridine-like
            "[F,Cl,Br,I]",  # Halogens
            "[N+](=O)[O-]",  # Nitro
        ]
        
        # Electron donating groups
        edg_patterns = [
            "[OH]",       # Hydroxyl
            "[OX2][CX4]", # Alkoxy
            "[NX3;H2,H1,H0]",  # Amino
            "[c][CH3]",   # Methyl on aromatic
        ]
        
        ewg_count = 0
        for pattern in ewg_patterns:
            matches = mol.GetSubstructMatches(Chem.MolFromSmarts(pattern))
            ewg_count += len(matches)
        
        edg_count = 0
        for pattern in edg_patterns:
            matches = mol.GetSubstructMatches(Chem.MolFromSmarts(pattern))
            edg_count += len(matches)
        
        return ewg_count, edg_count
    
    def calculate_hammett_sum(self, mol: Chem.Mol) -> float:
        """Calculate sum of Hammett substituent constants (simplified)."""
        # Simplified Hammett constants
        hammett_values = {
            'F': 0.06, 'Cl': 0.23, 'Br': 0.23, 'I': 0.18,
            'NO2': 0.78, 'CN': 0.66, 'CHO': 0.42,
            'OH': -0.37, 'OCH3': -0.27, 'NH2': -0.66,
            'CH3': -0.17
        }
        
        total_hammett = 0.0
        
        # Check for common substituents
        if mol.HasSubstructMatch(Chem.MolFromSmarts("[F]")):
            total_hammett += hammett_values['F'] * len(mol.GetSubstructMatches(Chem.MolFromSmarts("[F]")))
        if mol.HasSubstructMatch(Chem.MolFromSmarts("[Cl]")):
            total_hammett += hammett_values['Cl'] * len(mol.GetSubstructMatches(Chem.MolFromSmarts("[Cl]")))
        if mol.HasSubstructMatch(Chem.MolFromSmarts("[N+](=O)[O-]")):
            total_hammett += hammett_values['NO2'] * len(mol.GetSubstructMatches(Chem.MolFromSmarts("[N+](=O)[O-]")))
        if mol.HasSubstructMatch(Chem.MolFromSmarts("[OH]")):
            total_hammett += hammett_values['OH'] * len(mol.GetSubstructMatches(Chem.MolFromSmarts("[OH]")))
        if mol.HasSubstructMatch(Chem.MolFromSmarts("[CH3]")):
            total_hammett += hammett_values['CH3'] * len(mol.GetSubstructMatches(Chem.MolFromSmarts("[CH3]")))
        
        return total_hammett
    
    def count_adjacent_sp2_atoms(self, mol: Chem.Mol) -> int:
        """Count sp2 atoms adjacent to carboxylic carbon."""
        carboxylic_carbons = self.get_carboxylic_carbons(mol)
        if not carboxylic_carbons:
            return 0
        
        c_idx = carboxylic_carbons[0][0]
        carbon = mol.GetAtomWithIdx(c_idx)
        
        sp2_count = 0
        for neighbor in carbon.GetNeighbors():
            if neighbor.GetHybridization() == Chem.HybridizationType.SP2:
                sp2_count += 1
        
        return sp2_count
    
    def check_conjugation(self, mol: Chem.Mol) -> bool:
        """Check if carboxylic acid is conjugated."""
        # Check for aromatic rings or alkenes adjacent to carbonyl
        conjugation_patterns = [
            "[CX3](=O)[c]",      # Aromatic carboxylic acid
            "[CX3](=O)[CX3]=[CX3]",  # α,β-unsaturated acid
        ]
        
        for pattern in conjugation_patterns:
            if mol.HasSubstructMatch(Chem.MolFromSmarts(pattern)):
                return True
        return False
    
    def calculate_features(self, smiles: str) -> Dict[str, Any]:
        """Calculate all carboxylic acid features for a given SMILES string."""
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            raise ValueError(f"Invalid SMILES string: {smiles}")
        
        if not self.is_carboxylic_acid(mol):
            raise ValueError(f"Molecule does not contain carboxylic acid functionality: {smiles}")
        
        # Add hydrogens for accurate calculations
        mol = Chem.AddHs(mol)
        
        features = self.features_template.copy()
        
        # Calculate each feature
        features["derivative_class"] = self.classify_derivative_class(mol)
        features["carbonyl_carbon_charge"] = round(self.calculate_carbonyl_carbon_charge(mol), 3)
        features["heteroatom_charge"] = round(self.calculate_heteroatom_charge(mol), 3)
        features["leaving_group_identity"] = self.identify_leaving_group(mol)
        features["predicted_pKa"] = round(self.calculate_pka_estimate(mol), 2)
        
        ewg_count, edg_count = self.calculate_ewg_edg_count(mol)
        features["electron_withdrawing_substituent_count"] = ewg_count
        features["electron_donating_substituent_count"] = edg_count
        
        features["substituent_hammett_sum"] = round(self.calculate_hammett_sum(mol), 3)
        features["steric_bulk"] = round(Descriptors.MolWt(mol), 2)
        features["buried_volume_percent"] = round(rdMolDescriptors.CalcExactMolWt(mol), 2)
        features["polar_surface_area"] = round(CalcTPSA(mol), 2)
        features["num_adjacent_sp2_atoms"] = self.count_adjacent_sp2_atoms(mol)
        features["conjugation_flag"] = self.check_conjugation(mol)
        
        return features


class ArylHalideFeatureCalculator:
    """Calculator for aryl halide molecular features."""
    
    def __init__(self):
        # Use the global features template for aryl halide
        self.features_template = features_template["aryl_halide"].copy()
    
    def is_aryl_halide(self, mol: Chem.Mol) -> bool:
        """Check if molecule contains aryl halide functionality."""
        patterns = [
            "[c][F,Cl,Br,I]",  # Halogen directly attached to aromatic carbon
        ]
        
        for pattern in patterns:
            if mol.HasSubstructMatch(Chem.MolFromSmarts(pattern)):
                return True
        return False
    
    def get_aryl_halogens(self, mol: Chem.Mol) -> list:
        """Get all aryl halogen atoms in the molecule."""
        pattern = "[c][F,Cl,Br,I]"
        matches = mol.GetSubstructMatches(Chem.MolFromSmarts(pattern))
        
        # Return halogen atom indices (second atom in each match)
        halogen_matches = [(match[1],) for match in matches]
        return halogen_matches
    
    def identify_halogen(self, mol: Chem.Mol) -> str:
        """Identify the halogen type."""
        halogen_atoms = self.get_aryl_halogens(mol)
        if not halogen_atoms:
            return "none"
        
        hal_idx = halogen_atoms[0][0]
        halogen = mol.GetAtomWithIdx(hal_idx)
        
        atomic_num = halogen.GetAtomicNum()
        if atomic_num == 9:
            return "fluorine"
        elif atomic_num == 17:
            return "chlorine"
        elif atomic_num == 35:
            return "bromine"
        elif atomic_num == 53:
            return "iodine"
        else:
            return "unknown"
    
    def calculate_bond_strength_proxy(self, mol: Chem.Mol) -> float:
        """Calculate halogen bond strength proxy."""
        halogen_type = self.identify_halogen(mol)
        
        # Bond dissociation energies (approximate, in kcal/mol)
        bond_energies = {
            "fluorine": 130,   # C-F bond is strongest
            "chlorine": 95,    # C-Cl bond
            "bromine": 80,     # C-Br bond
            "iodine": 65,      # C-I bond is weakest
            "unknown": 0,
            "none": 0
        }
        
        return bond_energies.get(halogen_type, 0)
    
    def calculate_ewg_edg_count(self, mol: Chem.Mol) -> tuple:
        """Calculate electron withdrawing and donating group counts."""
        # Electron withdrawing groups
        ewg_patterns = [
            "[CX3](=O)",      # Carbonyl
            "[N+](=O)[O-]",   # Nitro
            "[SX4](=O)(=O)",  # Sulfonyl
            "[CX1]#[NX1]",    # Cyano
            "[CX3](=O)[OX2H1]",  # Carboxylic acid
            "[CX3](=O)[OX2][CX4]",  # Ester
        ]
        
        # Electron donating groups
        edg_patterns = [
            "[OH]",           # Hydroxyl
            "[OX2][CX4]",     # Alkoxy
            "[NX3;H2,H1,H0]", # Amino
            "[c][CH3]",       # Methyl on aromatic
        ]
        
        ewg_count = 0
        for pattern in ewg_patterns:
            matches = mol.GetSubstructMatches(Chem.MolFromSmarts(pattern))
            ewg_count += len(matches)
        
        edg_count = 0
        for pattern in edg_patterns:
            matches = mol.GetSubstructMatches(Chem.MolFromSmarts(pattern))
            edg_count += len(matches)
        
        return ewg_count, edg_count
    
    def analyze_substituent_positions(self, mol: Chem.Mol) -> Dict[str, int]:
        """Analyze positions of substituents relative to halogen."""
        halogen_atoms = self.get_aryl_halogens(mol)
        if not halogen_atoms:
            return {"ortho": 0, "meta": 0, "para": 0}
        
        hal_idx = halogen_atoms[0][0]
        halogen = mol.GetAtomWithIdx(hal_idx)
        
        # Get the aromatic carbon bonded to halogen
        aromatic_carbon = None
        for neighbor in halogen.GetNeighbors():
            if neighbor.GetIsAromatic():
                aromatic_carbon = neighbor
                break
        
        if not aromatic_carbon:
            return {"ortho": 0, "meta": 0, "para": 0}
        
        # Simple counting based on ring substitution patterns
        # This is a simplified approach - real implementation would need graph analysis
        ortho_count = 0
        meta_count = 0
        para_count = 0
        
        # Count substituents (non-H, non-halogen atoms on aromatic ring)
        ring = aromatic_carbon.GetOwningMol().GetRingInfo()
        aromatic_rings = [ring.AtomRings()[i] for i in range(ring.NumRings()) 
                         if aromatic_carbon.GetIdx() in ring.AtomRings()[i]]
        
        if aromatic_rings:
            ring_atoms = aromatic_rings[0]
            hal_carbon_idx = aromatic_carbon.GetIdx()
            hal_position = ring_atoms.index(hal_carbon_idx)
            
            for i, atom_idx in enumerate(ring_atoms):
                atom = mol.GetAtomWithIdx(atom_idx)
                # Check if atom has non-hydrogen substituents
                has_substituent = any(neighbor.GetAtomicNum() not in [1, 6] or 
                                    (neighbor.GetAtomicNum() == 6 and not neighbor.GetIsAromatic())
                                    for neighbor in atom.GetNeighbors())
                
                if has_substituent and i != hal_position:
                    distance = min(abs(i - hal_position), len(ring_atoms) - abs(i - hal_position))
                    if distance == 1:
                        ortho_count += 1
                    elif distance == 2:
                        meta_count += 1
                    elif distance == 3:
                        para_count += 1
        
        return {"ortho": ortho_count, "meta": meta_count, "para": para_count}
    
    def calculate_reduction_potential_proxy(self, mol: Chem.Mol) -> float:
        """Calculate reduction potential proxy based on electron deficiency."""
        # More electron-withdrawing groups = more positive reduction potential
        ewg_count, edg_count = self.calculate_ewg_edg_count(mol)
        
        # Base potential varies by halogen
        halogen_type = self.identify_halogen(mol)
        base_potentials = {
            "fluorine": -2.5,   # Hardest to reduce
            "chlorine": -2.0,
            "bromine": -1.8,
            "iodine": -1.5,     # Easiest to reduce
            "unknown": 0,
            "none": 0
        }
        
        base_potential = base_potentials.get(halogen_type, 0)
        ewg_adjustment = ewg_count * 0.2  # EWG makes reduction easier (more positive)
        edg_adjustment = edg_count * (-0.1)  # EDG makes reduction harder (more negative)
        
        return base_potential + ewg_adjustment + edg_adjustment
    
    def check_heteroaromatic(self, mol: Chem.Mol) -> bool:
        """Check if the aromatic ring contains heteroatoms."""
        patterns = [
            "[c][F,Cl,Br,I]",  # Basic aryl halide
        ]
        
        for pattern in patterns:
            matches = mol.GetSubstructMatches(Chem.MolFromSmarts(pattern))
            for match in matches:
                hal_idx = match[1]
                halogen = mol.GetAtomWithIdx(hal_idx)
                
                # Get aromatic carbon
                for neighbor in halogen.GetNeighbors():
                    if neighbor.GetIsAromatic():
                        # Check if ring contains heteroatoms
                        ring_info = mol.GetRingInfo()
                        for ring_idx in range(ring_info.NumRings()):
                            ring_atoms = ring_info.AtomRings()[ring_idx]
                            if neighbor.GetIdx() in ring_atoms:
                                for atom_idx in ring_atoms:
                                    atom = mol.GetAtomWithIdx(atom_idx)
                                    if atom.GetAtomicNum() not in [1, 6]:  # Not H or C
                                        return True
        return False
    
    def count_heteroatoms_in_ring(self, mol: Chem.Mol) -> int:
        """Count heteroatoms in the aromatic ring containing the halogen."""
        halogen_atoms = self.get_aryl_halogens(mol)
        if not halogen_atoms:
            return 0
        
        hal_idx = halogen_atoms[0][0]
        halogen = mol.GetAtomWithIdx(hal_idx)
        
        # Get aromatic carbon
        aromatic_carbon = None
        for neighbor in halogen.GetNeighbors():
            if neighbor.GetIsAromatic():
                aromatic_carbon = neighbor
                break
        
        if not aromatic_carbon:
            return 0
        
        # Count heteroatoms in the ring
        ring_info = mol.GetRingInfo()
        for ring_idx in range(ring_info.NumRings()):
            ring_atoms = ring_info.AtomRings()[ring_idx]
            if aromatic_carbon.GetIdx() in ring_atoms:
                heteroatom_count = 0
                for atom_idx in ring_atoms:
                    atom = mol.GetAtomWithIdx(atom_idx)
                    if atom.GetAtomicNum() not in [1, 6]:  # Not H or C
                        heteroatom_count += 1
                return heteroatom_count
        
        return 0
    
    def calculate_steric_bulk_near_halogen(self, mol: Chem.Mol) -> float:
        """Calculate steric bulk near the halogen position."""
        # Simplified: count heavy atoms within 2 bonds of halogen
        halogen_atoms = self.get_aryl_halogens(mol)
        if not halogen_atoms:
            return 0.0
        
        hal_idx = halogen_atoms[0][0]
        halogen = mol.GetAtomWithIdx(hal_idx)
        
        # Count atoms within 2 bonds
        nearby_atoms = set()
        
        # 1 bond away
        for neighbor1 in halogen.GetNeighbors():
            if neighbor1.GetAtomicNum() != 1:  # Not hydrogen
                nearby_atoms.add(neighbor1.GetIdx())
                
                # 2 bonds away
                for neighbor2 in neighbor1.GetNeighbors():
                    if neighbor2.GetAtomicNum() != 1 and neighbor2.GetIdx() != hal_idx:
                        nearby_atoms.add(neighbor2.GetIdx())
        
        return float(len(nearby_atoms))
    
    def estimate_lumo_energy(self, mol: Chem.Mol) -> float:
        """Estimate LUMO energy (simplified)."""
        # Very simplified estimation based on electron-withdrawing groups
        ewg_count, edg_count = self.calculate_ewg_edg_count(mol)
        
        # Base LUMO energy for simple aryl halide
        base_lumo = -1.0  # eV
        
        # EWG lowers LUMO energy (more positive), EDG raises it (more negative)
        ewg_adjustment = ewg_count * 0.3
        edg_adjustment = edg_count * (-0.2)
        
        return base_lumo + ewg_adjustment + edg_adjustment
    
    def count_aromatic_rings(self, mol: Chem.Mol) -> int:
        """Count number of aromatic rings in the molecule."""
        ring_info = mol.GetRingInfo()
        aromatic_ring_count = 0
        
        for ring_idx in range(ring_info.NumRings()):
            ring_atoms = ring_info.AtomRings()[ring_idx]
            is_aromatic = all(mol.GetAtomWithIdx(atom_idx).GetIsAromatic() 
                            for atom_idx in ring_atoms)
            if is_aromatic:
                aromatic_ring_count += 1
        
        return aromatic_ring_count
    
    def calculate_distance_matrix(self, mol: Chem.Mol) -> list:
        """Calculate topological distance matrix (simplified)."""
        # Simplified - just return distances from halogen to all other heavy atoms
        halogen_atoms = self.get_aryl_halogens(mol)
        if not halogen_atoms:
            return []
        
        hal_idx = halogen_atoms[0][0]
        distances = []
        
        # Calculate shortest path distances from halogen to all other atoms
        for atom in mol.GetAtoms():
            if atom.GetIdx() != hal_idx and atom.GetAtomicNum() != 1:
                try:
                    distance = Chem.rdMolDescriptors.GetDistanceMatrix(mol)[hal_idx][atom.GetIdx()]
                    distances.append(distance)
                except:
                    distances.append(0)
        
        return distances[:10]  # Return first 10 distances to keep manageable
    
    def calculate_features(self, smiles: str) -> Dict[str, Any]:
        """Calculate all aryl halide features for a given SMILES string."""
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            raise ValueError(f"Invalid SMILES string: {smiles}")
        
        if not self.is_aryl_halide(mol):
            raise ValueError(f"Molecule does not contain aryl halide functionality: {smiles}")
        
        # Add hydrogens for accurate calculations
        mol = Chem.AddHs(mol)
        
        features = self.features_template.copy()
        
        # Calculate each feature
        features["halogen_identity"] = self.identify_halogen(mol)
        features["halogen_bond_strength_proxy"] = self.calculate_bond_strength_proxy(mol)
        
        ewg_count, edg_count = self.calculate_ewg_edg_count(mol)
        features["electron_withdrawing_substituent_count"] = ewg_count
        features["electron_donating_substituent_count"] = edg_count
        
        substituent_positions = self.analyze_substituent_positions(mol)
        features["substituent_positions"] = substituent_positions
        features["ortho_substituent_count"] = substituent_positions["ortho"]
        features["para_substituent_count"] = substituent_positions["para"]
        features["meta_substituent_count"] = substituent_positions["meta"]
        
        features["reduction_potential_proxy"] = round(self.calculate_reduction_potential_proxy(mol), 2)
        features["heteroaromatic_flag"] = self.check_heteroaromatic(mol)
        features["number_of_heteroatoms_in_ring"] = self.count_heteroatoms_in_ring(mol)
        features["steric_bulk_near_halogen"] = self.calculate_steric_bulk_near_halogen(mol)
        features["predicted_LUMO_energy"] = round(self.estimate_lumo_energy(mol), 2)
        features["aromatic_ring_count"] = self.count_aromatic_rings(mol)
        features["topological_distance_matrix"] = self.calculate_distance_matrix(mol)
        
        return features


class AmineFeatureCalculator:
    """Calculator for amine molecular features."""

    def __init__(self):
        # Use the global features template for amine
        self.features_template = features_template["amine"].copy()
        # Remove the note field as it's just documentation
        if "note" in self.features_template:
            del self.features_template["note"]

    def classify_amine_type(self, mol: Chem.Mol) -> str:
        """Classify the type of amine: aliphatic amine, aromatic amine, sulfonyl amide, amide, imine, others."""
        # Check for sulfonyl amide first (more specific than amide)
        sulfonyl_amide_pattern = Chem.MolFromSmarts('[NX3;H2,H1,H0][SX4](=O)(=O)')
        if mol.HasSubstructMatch(sulfonyl_amide_pattern):
            return "sulfonyl amide"
        
        # Check for amide: N connected to C=O
        amide_pattern = Chem.MolFromSmarts('[NX3;H2,H1,H0][CX3](=O)')
        if mol.HasSubstructMatch(amide_pattern):
            return "amide"
        
        # Check for imine: N=C
        imine_pattern = Chem.MolFromSmarts('[NX2]=[CX3]')
        if mol.HasSubstructMatch(imine_pattern):
            return "imine"
        
        # Check for aromatic heterocycles with NH or N
        aromatic_nh_patterns = [
            '[nH]',  # Pyrrole, imidazole, indole, etc.
            '[n;H0]c',  # Pyridine-like in aromatic ring
        ]
        
        for pattern in aromatic_nh_patterns:
            if mol.HasSubstructMatch(Chem.MolFromSmarts(pattern)):
                return "aromatic amine"
        
        # For basic amines, get nitrogen atoms
        amine_nitrogens = self.get_amine_nitrogens(mol)
        if not amine_nitrogens:
            return "others"
        
        n_idx = amine_nitrogens[0][0]
        nitrogen = mol.GetAtomWithIdx(n_idx)
        
        # Check if nitrogen is directly connected to aromatic carbon
        direct_aromatic_connections = 0
        for neighbor in nitrogen.GetNeighbors():
            if neighbor.GetIsAromatic():
                direct_aromatic_connections += 1
        
        if direct_aromatic_connections > 0:
            return "aromatic amine"
        
        # Check for benzylic and phenethyl amines (aromatic through carbon chain)
        # Pattern for -CH2-aromatic or -CH2CH2-aromatic connected to nitrogen
        benzyl_patterns = [
            '[NX3;H2,H1,H0][CH2]c',  # Benzylamine pattern
            '[NX3;H2,H1,H0][CH2][CH2]c',  # Phenethylamine pattern
            '[NX3;H2,H1,H0][CH2]c1:[c,n]:[c,n]:[c,n]:[c,n]:[c,n]:1',  # More specific benzyl
            '[NX3;H2,H1,H0][CH2][CH2]c1:[c,n]:[c,n]:[c,n]:[c,n]:[c,n]:1',  # More specific phenethyl
        ]
        
        for pattern in benzyl_patterns:
            if mol.HasSubstructMatch(Chem.MolFromSmarts(pattern)):
                return "aromatic amine"
        
        # Check if it's aliphatic (connected only to sp3 carbons and hydrogens)
        is_aliphatic = True
        for neighbor in nitrogen.GetNeighbors():
            if neighbor.GetAtomicNum() == 1:  # Hydrogen
                continue
            elif neighbor.GetAtomicNum() == 6:  # Carbon
                if neighbor.GetHybridization() != Chem.HybridizationType.SP3:
                    is_aliphatic = False
                    break
            else:  # Other atoms (but not if it's part of amide/sulfonyl amide already checked)
                is_aliphatic = False
                break
        
        if is_aliphatic:
            return "aliphatic amine"
        
        return "others"

    def is_amine(self, mol: Chem.Mol) -> bool:
        """Check if molecule contains amine functionality (including amides, imines, etc.)."""
        # Broader pattern to include amines, amides, imines, etc.
        patterns = [
            "[N;H2,H1,H0;!$(N=*);!$(N#*);!$([N-]);!$(N[O,N]=O)]",  # Basic amine
            "[NX3;H2,H1,H0][CX3](=O)",  # Amide
            "[NX3;H2,H1,H0][SX4](=O)(=O)",  # Sulfonyl amide
            "[NX2]=[CX3]",  # Imine
            "[nH]",  # Aromatic NH (pyrrole, imidazole, indole, etc.)
            "[n;H0]",  # Aromatic nitrogen (pyridine-like when part of larger amine system)
        ]
        
        for pattern in patterns:
            if mol.HasSubstructMatch(Chem.MolFromSmarts(pattern)):
                return True
        return False

    def get_amine_nitrogens(self, mol: Chem.Mol) -> list:
        """Get all amine nitrogen atoms in the molecule."""
        # Use broader patterns to capture different nitrogen types
        patterns = [
            "[N;H2,H1,H0;!$(N=*);!$(N#*);!$([N-]);!$(N[O,N]=O)]",  # Basic amine
            "[NX3;H2,H1,H0][CX3](=O)",  # Amide
            "[NX3;H2,H1,H0][SX4](=O)(=O)",  # Sulfonyl amide
            "[NX2]=[CX3]",  # Imine
            "[nH]",  # Aromatic NH
            "[n;H0]",  # Aromatic nitrogen (when part of larger system)
        ]
        
        matches = []
        for pattern in patterns:
            pattern_matches = mol.GetSubstructMatches(Chem.MolFromSmarts(pattern))
            matches.extend(pattern_matches)
        
        # Remove duplicates while preserving order
        seen = set()
        unique_matches = []
        for match in matches:
            if match not in seen:
                seen.add(match)
                unique_matches.append(match)
        
        return unique_matches

    def calculate_degree_of_substitution(self, mol: Chem.Mol) -> int:
        """Calculate the degree of substitution of the amine nitrogen."""
        amine_nitrogens = self.get_amine_nitrogens(mol)
        if not amine_nitrogens:
            return 0

        # Take the first amine nitrogen (primary functionality)
        n_idx = amine_nitrogens[0][0]
        nitrogen = mol.GetAtomWithIdx(n_idx)

        # Count non-hydrogen neighbors
        heavy_neighbors = sum(
            1 for neighbor in nitrogen.GetNeighbors() if neighbor.GetAtomicNum() != 1
        )
        return heavy_neighbors

    def calculate_nitrogen_hybridization(self, mol: Chem.Mol) -> str:
        """Determine nitrogen hybridization state."""
        amine_nitrogens = self.get_amine_nitrogens(mol)
        if not amine_nitrogens:
            return "none"

        n_idx = amine_nitrogens[0][0]
        nitrogen = mol.GetAtomWithIdx(n_idx)

        if nitrogen.GetHybridization() == Chem.HybridizationType.SP3:
            return "sp3"
        elif nitrogen.GetHybridization() == Chem.HybridizationType.SP2:
            return "sp2"
        elif nitrogen.GetHybridization() == Chem.HybridizationType.SP:
            return "sp"
        else:
            return "unknown"

    def calculate_ewg_edg_count(self, mol: Chem.Mol) -> tuple:
        """Calculate electron withdrawing and donating group counts."""
        # Electron withdrawing groups
        ewg_patterns = [
            "[CX3](=O)",  # Carbonyl
            "[NX3+]",  # Quaternary nitrogen
            "[SX4](=O)(=O)",  # Sulfonyl
            "[CX3](=[OX1])[OX2H1]",  # Carboxylic acid
            "[CX3](=[OX1])[OX2][CX4]",  # Ester
            "[c]:[n]",  # Pyridine-like
            "[F,Cl,Br,I]",  # Halogens
        ]

        # Electron donating groups
        edg_patterns = [
            "[OH]",  # Hydroxyl
            "[OR]",  # Alkoxy
            "[NX3;H2,H1,H0]",  # Amino
            "[c][CH3]",  # Methyl on aromatic
        ]

        ewg_count = 0
        for pattern in ewg_patterns:
            matches = mol.GetSubstructMatches(Chem.MolFromSmarts(pattern))
            ewg_count += len(matches)

        edg_count = 0
        for pattern in edg_patterns:
            matches = mol.GetSubstructMatches(Chem.MolFromSmarts(pattern))
            edg_count += len(matches)

        return ewg_count, edg_count

    def calculate_steric_bulk(self, mol: Chem.Mol) -> float:
        """Calculate steric bulk using molecular weight as a proxy."""
        return Descriptors.MolWt(mol)

    def calculate_buried_volume_percent(self, mol: Chem.Mol) -> float:
        """Calculate buried volume percentage (approximated using molecular volume)."""
        # Using molecular weight as a proxy for volume since MolVolume is not available
        # in all RDKit versions
        try:
            from rdkit.Chem import rdMolDescriptors

            return rdMolDescriptors.CalcExactMolWt(mol)
        except:
            return Descriptors.MolWt(mol)

    def calculate_aromatic_connections(self, mol: Chem.Mol) -> int:
        """Count number of aromatic connections to the amine nitrogen."""
        amine_nitrogens = self.get_amine_nitrogens(mol)
        if not amine_nitrogens:
            return 0

        n_idx = amine_nitrogens[0][0]
        nitrogen = mol.GetAtomWithIdx(n_idx)

        aromatic_count = 0
        for neighbor in nitrogen.GetNeighbors():
            if neighbor.GetIsAromatic():
                aromatic_count += 1

        return aromatic_count

    def calculate_heteroatom_substituents(self, mol: Chem.Mol) -> int:
        """Count heteroatom substituents on the amine nitrogen."""
        amine_nitrogens = self.get_amine_nitrogens(mol)
        if not amine_nitrogens:
            return 0

        n_idx = amine_nitrogens[0][0]
        nitrogen = mol.GetAtomWithIdx(n_idx)

        heteroatom_count = 0
        for neighbor in nitrogen.GetNeighbors():
            if neighbor.GetAtomicNum() not in [1, 6]:  # Not H or C
                heteroatom_count += 1

        return heteroatom_count

    def calculate_halogen_substituents(self, mol: Chem.Mol) -> int:
        """Count halogen substituents."""
        halogen_pattern = Chem.MolFromSmarts("[F,Cl,Br,I]")
        matches = mol.GetSubstructMatches(halogen_pattern)
        return len(matches)

    def calculate_pka_estimate(self, mol: Chem.Mol) -> float:
        """Estimate pKa for amine (basic pKa around 9-11 for simple amines)."""
        # This is a simplified estimation
        # Real pKa prediction would require more sophisticated methods
        base_pka = 10.0

        # Adjust based on substitution
        degree = self.calculate_degree_of_substitution(mol)
        if degree == 1:  # Primary amine
            adjustment = 0.5
        elif degree == 2:  # Secondary amine
            adjustment = 0.0
        elif degree == 3:  # Tertiary amine
            adjustment = -0.5
        else:
            adjustment = 0.0

        # Adjust for aromatic connections (electron withdrawing)
        aromatic_connections = self.calculate_aromatic_connections(mol)
        aromatic_adjustment = -1.0 * aromatic_connections

        return base_pka + adjustment + aromatic_adjustment

    def calculate_nucleophilicity_parameter(self, mol: Chem.Mol) -> float:
        """Calculate nucleophilicity parameter (simplified)."""
        # Simplified nucleophilicity based on electron density and sterics
        pka = self.calculate_pka_estimate(mol)
        steric_factor = 1.0 / (1.0 + self.calculate_steric_bulk(mol) / 100.0)
        return pka * steric_factor

    def calculate_features(self, smiles: str) -> Dict[str, Any]:
        """Calculate all amine features for a given SMILES string."""
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            raise ValueError(f"Invalid SMILES string: {smiles}")

        if not self.is_amine(mol):
            raise ValueError(f"Molecule does not contain amine functionality: {smiles}")

        # Add hydrogens for accurate calculations
        mol = Chem.AddHs(mol)

        features = self.features_template.copy()

        # Calculate each feature
        features["degree_of_substitution"] = self.calculate_degree_of_substitution(mol)
        features["nitrogen_hybridization"] = self.calculate_nitrogen_hybridization(mol)
        features["predicted_pKa"] = round(self.calculate_pka_estimate(mol), 2)
        features["nucleophilicity_parameter"] = round(
            self.calculate_nucleophilicity_parameter(mol), 2
        )

        ewg_count, edg_count = self.calculate_ewg_edg_count(mol)
        features["electron_withdrawing_substituent_count"] = ewg_count
        features["electron_donating_substituent_count"] = edg_count

        features["steric_bulk"] = round(self.calculate_steric_bulk(mol), 2)
        features["buried_volume_percent"] = round(
            self.calculate_buried_volume_percent(mol), 2
        )
        features["num_aromatic_connections"] = self.calculate_aromatic_connections(mol)
        features["num_heteroatom_substituents"] = (
            self.calculate_heteroatom_substituents(mol)
        )
        features["num_halogen_substituents"] = self.calculate_halogen_substituents(mol)
        features["hydrogen_bond_donors"] = NumHDonors(mol)
        features["hydrogen_bond_acceptors"] = NumHAcceptors(mol)
        features["polar_surface_area"] = round(CalcTPSA(mol), 2)
        features["class"] = self.classify_amine_type(mol)

        return features


def detect_molecule_type(smiles: str) -> str:
    """Detect the type of molecule from SMILES string."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"Invalid SMILES string: {smiles}")
    
    # Check for each functional group
    amine_calc = AmineFeatureCalculator()
    carboxyl_calc = CarboxylicAcidFeatureCalculator()
    aryl_halide_calc = ArylHalideFeatureCalculator()
    
    if amine_calc.is_amine(mol):
        return "amine"
    elif carboxyl_calc.is_carboxylic_acid(mol):
        return "carboxylic_acid"
    elif aryl_halide_calc.is_aryl_halide(mol):
        return "aryl_halide"
    else:
        raise ValueError(f"Molecule type not supported. Must contain amine, carboxylic acid, or aryl halide functionality: {smiles}")


def calculate_molecular_features(smiles: str, molecule_type: str = None) -> Dict[str, Any]:
    """Calculate molecular features based on detected or specified molecule type."""
    if molecule_type is None:
        molecule_type = detect_molecule_type(smiles)
    
    if molecule_type == "amine":
        calculator = AmineFeatureCalculator()
        features = calculator.calculate_features(smiles)
    elif molecule_type == "carboxylic_acid":
        calculator = CarboxylicAcidFeatureCalculator()
        features = calculator.calculate_features(smiles)
    elif molecule_type == "aryl_halide":
        calculator = ArylHalideFeatureCalculator()
        features = calculator.calculate_features(smiles)
    else:
        raise ValueError(f"Unsupported molecule type: {molecule_type}")
    
    return {
        "smiles": smiles,
        "molecule_type": molecule_type,
        "features": features
    }


def main():
    """Main function for command-line interface."""
    parser = argparse.ArgumentParser(
        description="Calculate molecular features for reactivity calculations",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  python calc_feature.py --smiles "CCN"                    # Amine
  python calc_feature.py --smiles "CC(=O)O"                # Carboxylic acid
  python calc_feature.py --smiles "c1ccc(Cl)cc1"           # Aryl halide
  python calc_feature.py --smiles "CCN" --type amine       # Specify type
  python calc_feature.py --interactive
        """,
    )

    parser.add_argument(
        "--smiles", type=str, help="SMILES string of the molecule"
    )

    parser.add_argument(
        "--type", type=str, choices=["amine", "carboxylic_acid", "aryl_halide"],
        help="Molecule type (auto-detected if not specified)"
    )

    parser.add_argument(
        "--interactive", action="store_true", help="Run in interactive mode"
    )

    parser.add_argument("--output", type=str, help="Output file path for JSON results")

    args = parser.parse_args()

    if args.interactive or not args.smiles:
        # Interactive mode
        print("Molecular Feature Calculator")
        print("=" * 60)
        print("Supports: Amines, Carboxylic Acids, Aryl Halides")
        print("=" * 60)

        while True:
            try:
                smiles = input(
                    "\nEnter SMILES string (or 'quit' to exit): "
                ).strip()

                if smiles.lower() in ["quit", "exit", "q"]:
                    print("Goodbye!")
                    break

                if not smiles:
                    print("Please enter a valid SMILES string.")
                    continue

                result = calculate_molecular_features(smiles, args.type)

                print(f"\nDetected molecule type: {result['molecule_type']}")
                print("Calculated Features:")
                print("=" * 40)
                print(json.dumps(result, indent=2))

            except ValueError as e:
                print(f"Error: {e}")
            except KeyboardInterrupt:
                print("\nGoodbye!")
                break
            except Exception as e:
                print(f"Unexpected error: {e}")

    else:
        # Command-line mode
        try:
            result = calculate_molecular_features(args.smiles, args.type)

            if args.output:
                with open(args.output, "w") as f:
                    json.dump(result, f, indent=2)
                print(f"Results saved to {args.output}")
            else:
                print(json.dumps(result, indent=2))

        except ValueError as e:
            print(f"Error: {e}", file=sys.stderr)
            sys.exit(1)
        except Exception as e:
            print(f"Unexpected error: {e}", file=sys.stderr)
            sys.exit(1)


if __name__ == "__main__":
    main()
