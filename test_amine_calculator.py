#!/usr/bin/env python3
"""
Test Script for Amine Feature Calculator
Tests the application with a comprehensive dataset of amines and generates a report.
"""

import csv
import json
import sys
import pandas as pd
from typing import Dict, List, Any
import traceback

# Import the calculator from our main module
sys.path.append('.')
from calc_feature import AmineFeatureCalculator

def load_test_data(csv_file: str) -> List[Dict[str, str]]:
    """Load test amine data from CSV file."""
    test_data = []
    with open(csv_file, 'r', encoding='utf-8') as f:
        reader = csv.DictReader(f)
        for row in reader:
            test_data.append(row)
    return test_data

def test_single_amine(calculator: AmineFeatureCalculator, amine_data: Dict[str, str]) -> Dict[str, Any]:
    """Test a single amine and return results."""
    result = {
        'name': amine_data['name'],
        'smiles': amine_data['smiles'],
        'expected_class': amine_data['expected_class'],
        'description': amine_data['description'],
        'success': False,
        'actual_class': None,
        'class_match': False,
        'features': None,
        'error': None
    }
    
    try:
        features = calculator.calculate_features(amine_data['smiles'])
        result['success'] = True
        result['actual_class'] = features['class']
        result['class_match'] = features['class'] == amine_data['expected_class']
        result['features'] = features
    except Exception as e:
        result['error'] = str(e)
        result['success'] = False
    
    return result

def generate_summary_report(results: List[Dict[str, Any]]) -> Dict[str, Any]:
    """Generate a summary report of the test results."""
    total_tests = len(results)
    successful_tests = sum(1 for r in results if r['success'])
    failed_tests = total_tests - successful_tests
    
    # Classification accuracy
    class_matches = sum(1 for r in results if r['success'] and r['class_match'])
    classification_accuracy = (class_matches / successful_tests * 100) if successful_tests > 0 else 0
    
    # Count by expected class
    class_counts = {}
    class_success = {}
    class_accuracy = {}
    
    for result in results:
        expected = result['expected_class']
        if expected not in class_counts:
            class_counts[expected] = 0
            class_success[expected] = 0
        
        class_counts[expected] += 1
        if result['success']:
            class_success[expected] += 1
    
    for class_name in class_counts:
        success_rate = (class_success[class_name] / class_counts[class_name] * 100) if class_counts[class_name] > 0 else 0
        class_accuracy[class_name] = success_rate
    
    # Feature statistics for successful tests
    feature_stats = {}
    if successful_tests > 0:
        feature_names = results[0]['features'].keys() if results[0]['success'] else []
        for feature in feature_names:
            values = [r['features'][feature] for r in results if r['success'] and r['features'][feature] is not None]
            if values:
                if isinstance(values[0], (int, float)):
                    feature_stats[feature] = {
                        'min': min(values),
                        'max': max(values),
                        'avg': sum(values) / len(values)
                    }
                else:
                    # For non-numeric features, count occurrences
                    unique_values = list(set(values))
                    feature_stats[feature] = {
                        'unique_values': unique_values,
                        'count': len(unique_values)
                    }
    
    return {
        'total_tests': total_tests,
        'successful_tests': successful_tests,
        'failed_tests': failed_tests,
        'success_rate': (successful_tests / total_tests * 100) if total_tests > 0 else 0,
        'classification_accuracy': classification_accuracy,
        'class_counts': class_counts,
        'class_accuracy': class_accuracy,
        'feature_statistics': feature_stats
    }

def main():
    """Main test function."""
    print("🧪 Amine Feature Calculator - Comprehensive Testing")
    print("=" * 60)
    
    # Load test data
    try:
        test_data = load_test_data('test_amines.csv')
        print(f"📊 Loaded {len(test_data)} test compounds")
    except FileNotFoundError:
        print("❌ Error: test_amines.csv not found!")
        return
    except Exception as e:
        print(f"❌ Error loading test data: {e}")
        return
    
    # Initialize calculator
    calculator = AmineFeatureCalculator()
    
    # Run tests
    print("\n🚀 Running tests...")
    results = []
    
    for i, amine_data in enumerate(test_data, 1):
        print(f"Testing {i}/{len(test_data)}: {amine_data['name']}", end=" ... ")
        
        result = test_single_amine(calculator, amine_data)
        results.append(result)
        
        if result['success']:
            if result['class_match']:
                print("✅ PASS")
            else:
                print(f"⚠️  PASS (class mismatch: expected '{result['expected_class']}', got '{result['actual_class']}')")
        else:
            print(f"❌ FAIL ({result['error']})")
    
    # Generate summary report
    print("\n📈 Generating summary report...")
    summary = generate_summary_report(results)
    
    # Print summary
    print("\n" + "=" * 60)
    print("📋 TEST SUMMARY REPORT")
    print("=" * 60)
    print(f"Total Tests: {summary['total_tests']}")
    print(f"Successful: {summary['successful_tests']} ({summary['success_rate']:.1f}%)")
    print(f"Failed: {summary['failed_tests']}")
    print(f"Classification Accuracy: {summary['classification_accuracy']:.1f}%")
    
    print("\n📊 Success Rate by Class:")
    for class_name, accuracy in summary['class_accuracy'].items():
        count = summary['class_counts'][class_name]
        print(f"  {class_name}: {accuracy:.1f}% ({count} tests)")
    
    print("\n📈 Feature Statistics (Numeric Features):")
    for feature, stats in summary['feature_statistics'].items():
        if 'min' in stats:  # Numeric feature
            print(f"  {feature}:")
            print(f"    Min: {stats['min']:.2f}")
            print(f"    Max: {stats['max']:.2f}")
            print(f"    Avg: {stats['avg']:.2f}")
    
    print("\n🔍 Non-Numeric Feature Distribution:")
    for feature, stats in summary['feature_statistics'].items():
        if 'unique_values' in stats:  # Non-numeric feature
            print(f"  {feature}: {stats['count']} unique values")
            if len(stats['unique_values']) <= 10:  # Show if not too many
                print(f"    Values: {', '.join(map(str, stats['unique_values']))}")
    
    # Save detailed results
    print("\n💾 Saving detailed results...")
    
    # Save as JSON
    with open('test_results.json', 'w', encoding='utf-8') as f:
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
            'expected_class': result['expected_class'],
            'actual_class': result['actual_class'],
            'class_match': result['class_match'],
            'success': result['success'],
            'error': result['error']
        }
        
        if result['success'] and result['features']:
            row.update(result['features'])
        
        csv_results.append(row)
    
    df = pd.DataFrame(csv_results)
    df.to_csv('test_results.csv', index=False, encoding='utf-8')
    
    print("✅ Results saved to:")
    print("   - test_results.json (detailed)")
    print("   - test_results.csv (tabular)")
    
    # Show some interesting findings
    print("\n🔬 Interesting Findings:")
    
    # Classification mismatches
    mismatches = [r for r in results if r['success'] and not r['class_match']]
    if mismatches:
        print(f"\n⚠️  Classification Mismatches ({len(mismatches)}):")
        for result in mismatches[:5]:  # Show first 5
            print(f"  {result['name']}: expected '{result['expected_class']}', got '{result['actual_class']}'")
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
    
    print(f"\n🎉 Testing completed! Overall success rate: {summary['success_rate']:.1f}%")

if __name__ == "__main__":
    main()
