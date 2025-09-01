#!/usr/bin/env python3
"""
Comprehensive Test Script for Multi-Functional Group Feature Calculator
Tests amines, carboxylic acids, and aryl halides.
"""

import csv
import json
import sys
import pandas as pd
from typing import Dict, List, Any
import traceback

# Import the calculator functions from our main module
sys.path.append('.')
from calc_feature import calculate_molecular_features, detect_molecule_type

def load_test_data(csv_file: str) -> List[Dict[str, str]]:
    """Load test data from CSV file."""
    test_data = []
    with open(csv_file, 'r', encoding='utf-8') as f:
        reader = csv.DictReader(f)
        for row in reader:
            test_data.append(row)
    return test_data

def test_single_molecule(molecule_data: Dict[str, str]) -> Dict[str, Any]:
    """Test a single molecule and return results."""
    result = {
        'name': molecule_data['name'],
        'smiles': molecule_data['smiles'],
        'expected_type': molecule_data['expected_type'],
        'description': molecule_data['description'],
        'success': False,
        'detected_type': None,
        'type_match': False,
        'features': None,
        'error': None
    }
    
    try:
        # Test molecule detection
        detected_type = detect_molecule_type(molecule_data['smiles'])
        result['detected_type'] = detected_type
        result['type_match'] = detected_type == molecule_data['expected_type']
        
        # Calculate features
        calc_result = calculate_molecular_features(molecule_data['smiles'])
        result['success'] = True
        result['features'] = calc_result['features']
        
    except Exception as e:
        result['error'] = str(e)
        result['success'] = False
    
    return result

def generate_summary_report(results: List[Dict[str, Any]]) -> Dict[str, Any]:
    """Generate a summary report of the test results."""
    total_tests = len(results)
    successful_tests = sum(1 for r in results if r['success'])
    failed_tests = total_tests - successful_tests
    
    # Type detection accuracy
    type_matches = sum(1 for r in results if r['success'] and r['type_match'])
    detection_accuracy = (type_matches / successful_tests * 100) if successful_tests > 0 else 0
    
    # Count by expected type
    type_counts = {}
    type_success = {}
    
    for result in results:
        expected = result['expected_type']
        if expected not in type_counts:
            type_counts[expected] = 0
            type_success[expected] = 0
        
        type_counts[expected] += 1
        if result['success']:
            type_success[expected] += 1
    
    type_accuracy = {}
    for mol_type in type_counts:
        success_rate = (type_success[mol_type] / type_counts[mol_type] * 100) if type_counts[mol_type] > 0 else 0
        type_accuracy[mol_type] = success_rate
    
    return {
        'total_tests': total_tests,
        'successful_tests': successful_tests,
        'failed_tests': failed_tests,
        'success_rate': (successful_tests / total_tests * 100) if total_tests > 0 else 0,
        'detection_accuracy': detection_accuracy,
        'type_counts': type_counts,
        'type_accuracy': type_accuracy
    }

def main():
    """Main test function."""
    print("🧪 Multi-Functional Group Feature Calculator - Comprehensive Testing")
    print("=" * 80)
    
    # Load test data
    try:
        test_data = load_test_data('test_multi_functional.csv')
        print(f"📊 Loaded {len(test_data)} test compounds")
    except FileNotFoundError:
        print("❌ Error: test_multi_functional.csv not found!")
        return
    except Exception as e:
        print(f"❌ Error loading test data: {e}")
        return
    
    # Count by molecule type
    type_counts = {}
    for compound in test_data:
        mol_type = compound['expected_type']
        type_counts[mol_type] = type_counts.get(mol_type, 0) + 1
    
    print("\n📈 Test Distribution:")
    for mol_type, count in type_counts.items():
        print(f"  {mol_type}: {count} compounds")
    
    # Run tests
    print("\n🚀 Running tests...")
    results = []
    
    for i, molecule_data in enumerate(test_data, 1):
        print(f"Testing {i}/{len(test_data)}: {molecule_data['name']}", end=" ... ")
        
        result = test_single_molecule(molecule_data)
        results.append(result)
        
        if result['success']:
            if result['type_match']:
                print("✅ PASS")
            else:
                print(f"⚠️  PASS (type mismatch: expected '{result['expected_type']}', got '{result['detected_type']}')")
        else:
            print(f"❌ FAIL ({result['error']})")
    
    # Generate summary report
    print("\n📈 Generating summary report...")
    summary = generate_summary_report(results)
    
    # Print summary
    print("\n" + "=" * 80)
    print("📋 COMPREHENSIVE TEST SUMMARY REPORT")
    print("=" * 80)
    print(f"Total Tests: {summary['total_tests']}")
    print(f"Successful: {summary['successful_tests']} ({summary['success_rate']:.1f}%)")
    print(f"Failed: {summary['failed_tests']}")
    print(f"Type Detection Accuracy: {summary['detection_accuracy']:.1f}%")
    
    print("\n📊 Success Rate by Molecule Type:")
    for mol_type, accuracy in summary['type_accuracy'].items():
        count = summary['type_counts'][mol_type]
        print(f"  {mol_type}: {accuracy:.1f}% ({count} tests)")
    
    # Save detailed results
    print("\n💾 Saving detailed results...")
    
    # Save as JSON
    with open('multi_functional_test_results.json', 'w', encoding='utf-8') as f:
        json.dump({
            'summary': summary,
            'detailed_results': results
        }, f, indent=2, ensure_ascii=False)
    
    # Save as CSV for easy analysis
    csv_results = []
    for result in results:
        row = {
            'name': result['name'],
            'smiles': result['smiles'],
            'expected_type': result['expected_type'],
            'detected_type': result['detected_type'],
            'type_match': result['type_match'],
            'success': result['success'],
            'error': result['error'],
            'description': result['description']
        }
        
        if result['success'] and result['features']:
            # Add first few features for overview
            feature_keys = list(result['features'].keys())[:5]
            for key in feature_keys:
                row[f'feature_{key}'] = result['features'][key]
        
        csv_results.append(row)
    
    df = pd.DataFrame(csv_results)
    df.to_csv('multi_functional_test_results.csv', index=False, encoding='utf-8')
    
    print("✅ Results saved to:")
    print("   - multi_functional_test_results.json (detailed)")
    print("   - multi_functional_test_results.csv (tabular)")
    
    # Show some interesting findings
    print("\n🔬 Interesting Findings:")
    
    # Type detection mismatches
    mismatches = [r for r in results if r['success'] and not r['type_match']]
    if mismatches:
        print(f"\n⚠️  Type Detection Mismatches ({len(mismatches)}):")
        for result in mismatches[:5]:  # Show first 5
            print(f"  {result['name']}: expected '{result['expected_type']}', got '{result['detected_type']}'")
        if len(mismatches) > 5:
            print(f"  ... and {len(mismatches) - 5} more")
    
    # Failed tests
    failures = [r for r in results if not r['success']]
    if failures:
        print(f"\n❌ Failed Tests ({len(failures)}):")
        for result in failures[:3]:  # Show first 3
            print(f"  {result['name']}: {result['error']}")
        if len(failures) > 3:
            print(f"  ... and {len(failures) - 3} more")
    
    # Success by type breakdown
    print(f"\n📈 Detailed Results by Molecule Type:")
    for mol_type in summary['type_counts']:
        type_results = [r for r in results if r['expected_type'] == mol_type]
        successful = sum(1 for r in type_results if r['success'])
        matched = sum(1 for r in type_results if r['success'] and r['type_match'])
        total = len(type_results)
        
        print(f"\n  {mol_type.upper()}:")
        print(f"    Total: {total}")
        print(f"    Successful: {successful} ({successful/total*100:.1f}%)")
        print(f"    Correctly Detected: {matched} ({matched/total*100:.1f}%)")
        
        if successful > 0:
            # Show example feature ranges for successful tests
            successful_results = [r for r in type_results if r['success']]
            if successful_results and successful_results[0]['features']:
                features = successful_results[0]['features']
                numeric_features = []
                for key, value in features.items():
                    if isinstance(value, (int, float)):
                        values = [r['features'][key] for r in successful_results if r['features'].get(key) is not None]
                        if values:
                            numeric_features.append((key, min(values), max(values), sum(values)/len(values)))
                
                if numeric_features:
                    print(f"    Key Features (min/max/avg):")
                    for feat_name, min_val, max_val, avg_val in numeric_features[:3]:
                        print(f"      {feat_name}: {min_val:.2f}/{max_val:.2f}/{avg_val:.2f}")
    
    print(f"\n🎉 Testing completed! Overall success rate: {summary['success_rate']:.1f}%")
    print(f"🎯 Type detection accuracy: {summary['detection_accuracy']:.1f}%")

if __name__ == "__main__":
    main()
