#!/usr/bin/env python3
"""
Amide Formation Condition Recommendation System

This system analyzes acid and amine SMILES pairs and recommends 
the top 3 reaction conditions based on molecular features and 
established reaction rules.

Author: GitHub Copilot Assistant
"""

import json
import pandas as pd
import argparse
from typing import List, Dict, Tuple, Any
from rdkit import Chem
from rdkit.Chem import Descriptors
import sys
import os

# Import our existing feature calculators
from calc_feature import AmineFeatureCalculator, CarboxylicAcidFeatureCalculator


class AmideFormationRecommender:
    """Main class for recommending amide formation conditions."""
    
    def __init__(self, rules_file: str = "Rules/amide_formation.json"):
        """Initialize the recommender with reaction rules."""
        self.rules_file = rules_file
        self.rules = self.load_rules()
        self.amine_calc = AmineFeatureCalculator()
        self.acid_calc = CarboxylicAcidFeatureCalculator()
    
    def load_rules(self) -> List[Dict]:
        """Load amide formation rules from JSON file."""
        try:
            with open(self.rules_file, 'r', encoding='utf-8') as f:
                rules = json.load(f)
            
            # Normalize Unicode characters to standard ASCII
            rules = self._normalize_unicode_text(rules)
            
            print(f"✓ Loaded {len(rules)} amide formation rules")
            return rules
        except FileNotFoundError:
            print(f"❌ Error: Rules file '{self.rules_file}' not found")
            sys.exit(1)
        except json.JSONDecodeError as e:
            print(f"❌ Error parsing rules file: {e}")
            sys.exit(1)
    
    def _normalize_unicode_text(self, obj):
        """Recursively normalize Unicode characters in text to standard ASCII."""
        if isinstance(obj, dict):
            return {key: self._normalize_unicode_text(value) for key, value in obj.items()}
        elif isinstance(obj, list):
            return [self._normalize_unicode_text(item) for item in obj]
        elif isinstance(obj, str):
            # Replace common Unicode characters with ASCII equivalents
            text = obj
            text = text.replace('–', '-')      # En-dash to hyphen
            text = text.replace('—', '-')      # Em-dash to hyphen
            text = text.replace(''', "'")      # Smart quotes to regular quotes
            text = text.replace(''', "'")
            text = text.replace('"', '"')
            text = text.replace('"', '"')
            text = text.replace('‑', '-')      # Non-breaking hyphen to regular hyphen
            text = text.replace('°', ' degrees')  # Degree symbol
            return text
        else:
            return obj
    
    def analyze_substrate_features(self, acid_smiles: str, amine_smiles: str) -> Dict[str, Any]:
        """Analyze molecular features of acid and amine substrates."""
        try:
            # Validate SMILES by parsing them
            acid_mol = Chem.MolFromSmiles(acid_smiles)
            amine_mol = Chem.MolFromSmiles(amine_smiles)
            
            if acid_mol is None:
                raise ValueError(f"Invalid acid SMILES: {acid_smiles}")
            if amine_mol is None:
                raise ValueError(f"Invalid amine SMILES: {amine_smiles}")
            
            # Calculate features using SMILES strings (as expected by existing calculators)
            acid_features = self.acid_calc.calculate_features(acid_smiles)
            amine_features = self.amine_calc.calculate_features(amine_smiles)
            
            # Add basic molecular properties for decision making
            acid_mol_props = self._calculate_basic_properties(acid_mol)
            amine_mol_props = self._calculate_basic_properties(amine_mol)
            
            # Merge properties with features
            acid_features.update(acid_mol_props)
            amine_features.update(amine_mol_props)
            
            # Analyze substrate characteristics
            analysis = {
                'acid_smiles': acid_smiles,
                'amine_smiles': amine_smiles,
                'acid_features': acid_features,
                'amine_features': amine_features,
                'substrate_class': self.classify_substrate_pair(acid_features, amine_features),
                'complexity_score': self.calculate_complexity_score(acid_features, amine_features),
                'steric_hindrance': self.assess_steric_hindrance(acid_features, amine_features),
                'sensitivity_concerns': self.assess_sensitivity(acid_features, amine_features)
            }
            
            return analysis
            
        except Exception as e:
            print(f"❌ Error analyzing substrates: {e}")
            return None
    
    def _calculate_basic_properties(self, mol: Chem.Mol) -> Dict[str, Any]:
        """Calculate basic molecular properties for decision making."""
        try:
            mol_with_h = Chem.AddHs(mol)
            
            return {
                'molecular_weight': round(Descriptors.MolWt(mol), 2),
                'aromatic_rings': Descriptors.NumAromaticRings(mol),
                'chiral_centers': len(Chem.FindMolChiralCenters(mol, includeUnassigned=True)),
                'has_heteroatoms': any(atom.GetAtomicNum() not in [1, 6] for atom in mol.GetAtoms()),
                'has_acid_labile_groups': self._has_acid_labile_groups(mol),
                'conjugated': self._is_conjugated(mol)
            }
        except Exception as e:
            print(f"Warning: Error calculating basic properties: {e}")
            return {
                'molecular_weight': 0,
                'aromatic_rings': 0,
                'chiral_centers': 0,
                'has_heteroatoms': False,
                'has_acid_labile_groups': False,
                'conjugated': False
            }
    
    def _has_acid_labile_groups(self, mol: Chem.Mol) -> bool:
        """Check for acid-labile protecting groups."""
        acid_labile_patterns = [
            "[CH3][C]([CH3])([CH3])[O]",  # t-Butyl groups
            "[CH]([CH3])[O][CX3]=O",      # Isopropyl esters
            "[O][Si]",                     # Silyl ethers
            "[C@H]1[C@H]([O])[C@H]([O])[C@@H]([O])[C@H]([O])[C@H]1[O]",  # Sugars (simplified)
        ]
        
        for pattern in acid_labile_patterns:
            try:
                if mol.HasSubstructMatch(Chem.MolFromSmarts(pattern)):
                    return True
            except:
                continue
        return False
    
    def _is_conjugated(self, mol: Chem.Mol) -> bool:
        """Check for conjugated systems."""
        conjugation_patterns = [
            "[CX3]=[CX3]-[CX3]=[CX3]",    # Conjugated dienes
            "[CX3]=[CX3]-[c]",            # Alkene-aromatic conjugation
            "[CX3](=O)-[CX3]=[CX3]",      # α,β-unsaturated carbonyl
            "[c]:[c]:[c]:[c]",            # Extended aromatic systems
        ]
        
        for pattern in conjugation_patterns:
            try:
                if mol.HasSubstructMatch(Chem.MolFromSmarts(pattern)):
                    return True
            except:
                continue
        return False
    
    def classify_substrate_pair(self, acid_features: Dict, amine_features: Dict) -> str:
        """Classify the substrate pair for rule matching."""
        
        # Check for simple vs complex substrates
        is_simple_acid = (
            acid_features.get('molecular_weight', 0) < 200 and
            acid_features.get('aromatic_rings', 0) <= 1 and
            not acid_features.get('has_heteroatoms', True)
        )
        
        amine_class = amine_features.get('class', '')
        is_simple_amine = (
            amine_class in ['primary_amine', 'secondary_amine'] and
            amine_features.get('molecular_weight', 0) < 150 and
            amine_features.get('aromatic_rings', 0) <= 1
        )
        
        # Check for sterically hindered substrates
        is_hindered_acid = acid_features.get('steric_bulk', 0) > 200  # Using molecular weight as proxy
        is_hindered_amine = (
            amine_class == 'tertiary_amine' or
            amine_features.get('steric_bulk', 0) > 3.0 or
            'aromatic' in amine_class.lower()
        )
        
        # Check for sensitive substrates
        has_chiral_center = (
            acid_features.get('chiral_centers', 0) > 0 or
            amine_features.get('chiral_centers', 0) > 0
        )
        
        is_acid_sensitive = (
            has_chiral_center or
            acid_features.get('has_acid_labile_groups', False)
        )
        
        # Classification logic
        if is_simple_acid and is_simple_amine:
            return "simple_substrates"
        elif is_acid_sensitive:
            return "sensitive_substrates"
        elif is_hindered_acid or is_hindered_amine:
            return "hindered_substrates"
        elif 'aromatic' in amine_class.lower():
            return "aniline_substrates"
        else:
            return "general_substrates"
    
    def calculate_complexity_score(self, acid_features: Dict, amine_features: Dict) -> float:
        """Calculate overall complexity score for the substrate pair."""
        score = 0.0
        
        # Molecular weight contribution
        score += (acid_features.get('molecular_weight', 0) + amine_features.get('molecular_weight', 0)) / 100
        
        # Ring complexity
        score += (acid_features.get('aromatic_rings', 0) + amine_features.get('aromatic_rings', 0)) * 0.5
        
        # Heteroatom complexity
        if acid_features.get('has_heteroatoms', False):
            score += 1.0
        if amine_features.get('has_heteroatoms', False):
            score += 1.0
            
        # Chiral complexity
        score += (acid_features.get('chiral_centers', 0) + amine_features.get('chiral_centers', 0)) * 2.0
        
        return round(score, 2)
    
    def assess_steric_hindrance(self, acid_features: Dict, amine_features: Dict) -> str:
        """Assess overall steric hindrance level."""
        # Use molecular weight and steric bulk as proxies
        acid_bulk = acid_features.get('steric_bulk', acid_features.get('molecular_weight', 0))
        amine_bulk = amine_features.get('steric_bulk', amine_features.get('molecular_weight', 0))
        
        # Also consider amine class
        amine_class = amine_features.get('class', '')
        if amine_class == 'tertiary_amine':
            amine_bulk += 50  # Tertiary amines are more hindered
        
        total_hindrance = (acid_bulk + amine_bulk) / 100
        
        if total_hindrance < 3.0:
            return "low"
        elif total_hindrance < 6.0:
            return "moderate"
        else:
            return "high"
    
    def assess_sensitivity(self, acid_features: Dict, amine_features: Dict) -> List[str]:
        """Assess sensitivity concerns for the substrate pair."""
        concerns = []
        
        if acid_features.get('chiral_centers', 0) > 0 or amine_features.get('chiral_centers', 0) > 0:
            concerns.append("racemization_risk")
        
        if acid_features.get('has_acid_labile_groups', False):
            concerns.append("acid_labile_groups")
        
        amine_class = amine_features.get('class', '')
        if 'aromatic' in amine_class.lower():
            concerns.append("weak_nucleophile")
        
        if acid_features.get('conjugated', False):
            concerns.append("conjugated_system")
            
        return concerns
    
    def score_rule_compatibility(self, rule: Dict, analysis: Dict) -> float:
        """Score how well a rule matches the substrate analysis."""
        score = 0.0
        
        substrate_class = analysis['substrate_class']
        complexity = analysis['complexity_score']
        hindrance = analysis['steric_hindrance']
        concerns = analysis['sensitivity_concerns']
        
        rule_logic = rule['condition_logic'].lower()
        
        # Rule 1: Simple acids and unhindered amines
        if rule['rule_number'] == 1:
            if substrate_class == "simple_substrates":
                score += 10.0
            elif hindrance == "low":
                score += 7.0
            if "acid_labile_groups" in concerns:
                score -= 5.0  # Not suitable for acid-labile groups
        
        # Rule 2: Chiral or acid-sensitive acids
        elif rule['rule_number'] == 2:
            if "racemization_risk" in concerns:
                score += 10.0
            if "acid_labile_groups" in concerns:
                score += 8.0
            if substrate_class == "sensitive_substrates":
                score += 9.0
        
        # Rule 3: General acid-amine couplings (cost-effective)
        elif rule['rule_number'] == 3:
            if substrate_class == "general_substrates":
                score += 8.0
            if complexity < 5.0:  # Moderate complexity
                score += 6.0
            if hindrance == "moderate":
                score += 7.0
        
        # Rule 4: Primary amide formation or moderately hindered
        elif rule['rule_number'] == 4:
            amine_class = analysis['amine_features'].get('class', '')
            if amine_class == 'primary_amine':
                score += 9.0
            if hindrance == "moderate":
                score += 7.0
        
        # Rule 5: Hindered or weakly nucleophilic amines
        elif rule['rule_number'] == 5:
            if substrate_class == "hindered_substrates":
                score += 10.0
            if substrate_class == "aniline_substrates":
                score += 9.0
            if "weak_nucleophile" in concerns:
                score += 8.0
            if hindrance == "high":
                score += 9.0
        
        # Rule 6: Simple acetylations
        elif rule['rule_number'] == 6:
            if "acetic" in analysis['acid_smiles'].lower() or "CC(=O)O" in analysis['acid_smiles']:
                score += 10.0
            elif complexity < 3.0:  # Very simple substrates
                score += 6.0
        
        # Rule 7: Green chemistry / water as solvent
        elif rule['rule_number'] == 7:
            if complexity < 4.0:  # Suitable for simple to moderate complexity
                score += 6.0
            # Bonus for environmentally conscious choice
            score += 2.0
        
        # Rule 8: Very mild conditions required
        elif rule['rule_number'] == 8:
            if len(concerns) >= 2:  # Multiple sensitivity concerns
                score += 10.0
            if "racemization_risk" in concerns and "acid_labile_groups" in concerns:
                score += 9.0
            if complexity > 6.0:  # Very complex substrates
                score += 7.0
        
        # Penalty for overly complex conditions on simple substrates
        if substrate_class == "simple_substrates" and rule['rule_number'] in [2, 5, 8]:
            score -= 3.0
        
        return max(0.0, score)  # Ensure non-negative score
    
    def recommend_conditions(self, acid_smiles: str, amine_smiles: str) -> List[Dict]:
        """Recommend top 3 amide formation conditions for given substrates."""
        
        # Analyze substrate features
        analysis = self.analyze_substrate_features(acid_smiles, amine_smiles)
        if analysis is None:
            return []
        
        # Score all rules
        scored_rules = []
        for rule in self.rules:
            compatibility_score = self.score_rule_compatibility(rule, analysis)
            scored_rules.append({
                'rule': rule,
                'score': compatibility_score,
                'analysis': analysis
            })
        
        # Sort by score and return top 3
        scored_rules.sort(key=lambda x: x['score'], reverse=True)
        
        return scored_rules[:3]
    
    def format_recommendation(self, recommendation: Dict, rank: int) -> str:
        """Format a single recommendation for display."""
        rule = recommendation['rule']
        score = recommendation['score']
        
        output = f"\n🏆 RECOMMENDATION #{rank} (Score: {score:.1f})\n"
        output += f"Rule {rule['rule_number']}: {rule['condition_logic']}\n"
        output += f"{'='*60}\n"
        
        system = rule['recommended_system']
        
        output += f"Activation Reagent: {self._format_reagents(system['activation_reagent'])}\n"
        output += f"Base: {self._format_reagents(system['base'])}\n"
        output += f"Solvent: {self._format_reagents(system['solvent'])}\n"
        
        if system.get('additives'):
            output += f"Additives: {self._format_reagents(system['additives'])}\n"
        
        output += f"Temperature: {system['temperature']}\n"
        
        if system.get('notes'):
            output += f"Notes: {system['notes']}\n"
        
        return output
    
    def _format_reagents(self, reagents) -> str:
        """Format reagent list for display."""
        if isinstance(reagents, list):
            return " OR ".join(reagents)
        return str(reagents)
    
    def process_csv_file(self, csv_file: str, output_file: str = None) -> None:
        """Process CSV file with acid/amine SMILES pairs."""
        try:
            # Read CSV file
            df = pd.read_csv(csv_file, encoding='utf-8')
            
            # Validate required columns
            required_cols = ['acid_smiles', 'amine_smiles']
            missing_cols = [col for col in required_cols if col not in df.columns]
            if missing_cols:
                print(f"❌ Error: Missing required columns: {missing_cols}")
                print(f"Available columns: {list(df.columns)}")
                return
            
            print(f"✓ Processing {len(df)} acid-amine pairs from {csv_file}")
            
            results = []
            
            for idx, row in df.iterrows():
                acid_smiles = row['acid_smiles']
                amine_smiles = row['amine_smiles']
                
                print(f"\n📋 Processing pair {idx+1}/{len(df)}")
                print(f"Acid: {acid_smiles}")
                print(f"Amine: {amine_smiles}")
                
                recommendations = self.recommend_conditions(acid_smiles, amine_smiles)
                
                if recommendations:
                    for i, rec in enumerate(recommendations, 1):
                        print(self.format_recommendation(rec, i))
                        
                        # Store for CSV output
                        results.append({
                            'pair_id': idx + 1,
                            'acid_smiles': acid_smiles,
                            'amine_smiles': amine_smiles,
                            'recommendation_rank': i,
                            'rule_number': rec['rule']['rule_number'],
                            'score': rec['score'],
                            'condition_logic': rec['rule']['condition_logic'],
                            'activation_reagent': self._format_reagents(rec['rule']['recommended_system']['activation_reagent']),
                            'base': self._format_reagents(rec['rule']['recommended_system']['base']),
                            'solvent': self._format_reagents(rec['rule']['recommended_system']['solvent']),
                            'temperature': rec['rule']['recommended_system']['temperature'],
                            'substrate_class': rec['analysis']['substrate_class'],
                            'complexity_score': rec['analysis']['complexity_score'],
                            'steric_hindrance': rec['analysis']['steric_hindrance']
                        })
                else:
                    print("❌ No suitable recommendations found")
            
            # Save results to CSV if output file specified
            if output_file and results:
                results_df = pd.DataFrame(results)
                results_df.to_csv(output_file, index=False, encoding='utf-8')
                print(f"\n✓ Results saved to {output_file}")
                
        except FileNotFoundError:
            print(f"❌ Error: Input file '{csv_file}' not found")
        except Exception as e:
            print(f"❌ Error processing CSV file: {e}")


def main():
    """Main function for command line interface."""
    parser = argparse.ArgumentParser(
        description="Amide Formation Condition Recommendation System",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  python condition_recommendation.py (runs test_acid_amine_pairs.csv by default)
  python condition_recommendation.py --csv test_pairs.csv
  python condition_recommendation.py --csv test_pairs.csv --output results.csv
  python condition_recommendation.py --acid "CC(=O)O" --amine "CCN"
        """
    )
    
    group = parser.add_mutually_exclusive_group(required=False)
    group.add_argument('--csv', type=str, help='CSV file with acid_smiles and amine_smiles columns')
    group.add_argument('--acid', type=str, help='Single acid SMILES for testing')
    
    parser.add_argument('--amine', type=str, help='Single amine SMILES (required with --acid)')
    parser.add_argument('--output', type=str, help='Output CSV file for results')
    parser.add_argument('--rules', type=str, default='Rules/amide_formation.json', 
                       help='Path to amide formation rules JSON file')
    
    args = parser.parse_args()
    
    # Validate arguments
    if args.acid and not args.amine:
        parser.error("--amine is required when using --acid")
    
    # Initialize recommender
    recommender = AmideFormationRecommender(args.rules)
    
    # Default behavior: if no arguments provided, run test file
    if not args.csv and not args.acid:
        default_csv = "test_acid_amine_pairs.csv"
        default_output = "amide_recommendations.csv"
        
        if os.path.exists(default_csv):
            print("🧪 No arguments provided - running default test with test_acid_amine_pairs.csv")
            print(f"📄 Input: {default_csv}")
            print(f"📄 Output: {default_output}")
            print("=" * 60)
            recommender.process_csv_file(default_csv, default_output)
        else:
            print(f"❌ Default test file '{default_csv}' not found.")
            print("Please provide --csv or --acid arguments, or create the test file.")
            sys.exit(1)
    elif args.csv:
        # Process CSV file
        recommender.process_csv_file(args.csv, args.output)
    else:
        # Process single pair
        print(f"Analyzing: Acid={args.acid}, Amine={args.amine}")
        recommendations = recommender.recommend_conditions(args.acid, args.amine)
        
        if recommendations:
            for i, rec in enumerate(recommendations, 1):
                print(recommender.format_recommendation(rec, i))
        else:
            print("❌ No suitable recommendations found")


if __name__ == "__main__":
    main()

