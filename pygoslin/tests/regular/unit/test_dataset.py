import sys
import os
import csv
import unittest
import time
from pathlib import Path

from pygoslin.parser.Parser import RegularParser
from pygoslin.tests.regular.paths import DATASETS_DIR


class TestDataset(unittest.TestCase):

    def setUp(self):
        self.parser = RegularParser()
        self.datasets_dir = DATASETS_DIR

    def load_lipids_from_file(self, filepath, column=None):
        """Load lipid strings from a file (txt, csv, or tsv)

        Args:
            filepath: Path to the data file
            column: For CSV/TSV, which column to read (0-indexed).
                   If None, reads first non-empty column with data
        """
        lipids = []
        filepath = Path(filepath)

        if not filepath.exists():
            raise FileNotFoundError(f"Dataset file not found: {filepath}")

        with open(filepath, 'r', encoding='utf-8') as f:
            if filepath.suffix == '.txt':
                lipids = [line.strip() for line in f if line.strip()]
            elif filepath.suffix in ['.csv', '.tsv']:
                delimiter = '\t' if filepath.suffix == '.tsv' else ','
                reader = csv.reader(f, delimiter=delimiter)

                first_row = next(reader, None)
                col_idx = column if column is not None else 0

                if first_row:
                    is_header = any(h.lower() in ['lipid', 'name', 'species', 'shorthand', 'formula', 'intensity', 'sample']
                                   for h in first_row)

                    if not is_header and len(first_row) > col_idx and first_row[col_idx].strip():
                        lipids.append(first_row[col_idx].strip())

                for row in reader:
                    if row and len(row) > col_idx and row[col_idx].strip():
                        lipids.append(row[col_idx].strip())
            else:
                raise ValueError(f"Unsupported file format: {filepath.suffix}")

        return lipids

    def check_dataset_file(self, filepath, verbose=False):
        """Test all lipids in a dataset file"""
        lipids = self.load_lipids_from_file(filepath)

        results = {
            'total': len(lipids),
            'parsed': 0,
            'failed': 0,
            'failures': [],
            'successes': []
        }

        for lipid in lipids:
            try:
                result = self.parser.parse(lipid, raise_error=False)
                if result is not None:
                    results['parsed'] += 1
                    results['successes'].append(lipid)
                    if verbose:
                        print(f"VALID {lipid}")
                else:
                    results['failed'] += 1
                    results['failures'].append(lipid)
                    if verbose:
                        print(f"FAIL {lipid}")
            except Exception as e:
                results['failed'] += 1
                results['failures'].append(f"{lipid} (Error: {str(e)})")
                if verbose:
                    print(f"NOT VALID {lipid} - Exception: {e}")

        return results

    def print_results(self, filepath, results):
        """Print formatted test results"""
        print(f"\n{'='*60}")
        print(f"Dataset: {Path(filepath).name}")
        print(f"{'='*60}")
        print(f"Total:    {results['total']}")
        print(f"Parsed:   {results['parsed']} ({results['parsed']/results['total']*100:.1f}%)")
        print(f"Failed:   {results['failed']} ({results['failed']/results['total']*100:.1f}%)")

        if results.get('successes'):
            print(f"\nSuccessfully parsed ({len(results['successes'])}):")
            for success in results['successes'][:50]:
                print(f"  OK {success}")
            if len(results['successes']) > 50:
                print(f"  ... and {len(results['successes']) - 50} more")

        if results['failures'] and len(results['failures']) <= 20:
            print(f"\nFailed entries:")
            for failure in results['failures']:
                print(f"  FAIL {failure}")
        elif results['failures']:
            print(f"\nFirst 20 failed entries:")
            for failure in results['failures'][:20]:
                print(f"  FAIL {failure}")
            print(f"  ... and {len(results['failures']) - 20} more")

    def save_results_to_csv(self, results, output_filepath):
        """Save test results to CSV file with columns: Lipid, Status"""
        output_filepath = Path(output_filepath)
        output_filepath.parent.mkdir(parents=True, exist_ok=True)

        with open(output_filepath, 'w', newline='', encoding='utf-8') as f:
            writer = csv.writer(f)
            writer.writerow(['Lipid', 'Status'])

            for lipid in results.get('successes', []):
                writer.writerow([lipid, 'PARSED'])

            for lipid in results.get('failures', []):
                writer.writerow([lipid, 'FAILED'])

        print(f"\nResults saved to: {output_filepath}")
        print(f"  Parsed: {len(results.get('successes', []))}")
        print(f"  Failed: {len(results.get('failures', []))}")

    def benchmark_dataset(self, filepath, column=None, iterations=1):
        """Benchmark parsing speed on a dataset

        Args:
            filepath: Path to the data file
            column: For CSV/TSV, which column to read (0-indexed)
            iterations: Number of times to parse all lipids

        Returns:
            dict with timing information
        """
        lipids = self.load_lipids_from_file(filepath, column=column)

        if not lipids:
            return {'total_lipids': 0, 'total_time': 0, 'avg_time_ms': 0}

        start_time = time.time()

        for _ in range(iterations):
            for lipid in lipids:
                try:
                    self.parser.parse(lipid, raise_error=False)
                except Exception:
                    pass

        end_time = time.time()
        total_time = end_time - start_time
        total_parses = len(lipids) * iterations
        avg_time_ms = (total_time / total_parses) * 1000

        return {
            'total_lipids': len(lipids),
            'iterations': iterations,
            'total_parses': total_parses,
            'total_time_sec': total_time,
            'avg_time_ms': avg_time_ms
        }

    def print_benchmark(self, filepath, benchmark_results):
        """Print formatted benchmark results"""
        print(f"\n{'='*60}")
        print(f"Benchmark: {Path(filepath).name}")
        print(f"{'='*60}")
        print(f"Total lipids:     {benchmark_results['total_lipids']}")
        print(f"Iterations:       {benchmark_results['iterations']}")
        print(f"Total parses:     {benchmark_results['total_parses']}")
        print(f"Total time:       {benchmark_results['total_time_sec']:.3f} seconds")
        print(f"Avg per lipid:    {benchmark_results['avg_time_ms']:.2f} ms")

    def benchmark_comparison(self, filepath, column=None, iterations=1):
        """Benchmark comparison between RegularParser and ShorthandParser

        Returns:
            dict with results for both parsers
        """
        try:
            from pygoslin.parser.Parser import ShorthandParser
        except ImportError:
            print("Warning: ShorthandParser not found, skipping comparison")
            return None

        lipids = self.load_lipids_from_file(filepath, column=column)

        if not lipids:
            return None

        start_time = time.time()
        for _ in range(iterations):
            for lipid in lipids:
                try:
                    self.parser.parse(lipid, raise_error=False)
                except Exception:
                    pass
        lipid_parser_time = time.time() - start_time

        shorthand_parser = ShorthandParser()
        start_time = time.time()
        for _ in range(iterations):
            for lipid in lipids:
                try:
                    shorthand_parser.parse(lipid)
                except Exception:
                    pass
        shorthand_parser_time = time.time() - start_time

        total_parses = len(lipids) * iterations

        return {
            'total_lipids': len(lipids),
            'iterations': iterations,
            'total_parses': total_parses,
            'lipid_parser': {
                'total_time_sec': lipid_parser_time,
                'avg_time_ms': (lipid_parser_time / total_parses) * 1000
            },
            'shorthand_parser': {
                'total_time_sec': shorthand_parser_time,
                'avg_time_ms': (shorthand_parser_time / total_parses) * 1000
            }
        }

    def print_comparison(self, filepath, comparison_results):
        """Print formatted comparison results"""
        if comparison_results is None:
            return

        print(f"\n{'='*60}")
        print(f"Parser Comparison: {Path(filepath).name}")
        print(f"{'='*60}")
        print(f"Total lipids:     {comparison_results['total_lipids']}")
        print(f"Iterations:       {comparison_results['iterations']}")
        print(f"Total parses:     {comparison_results['total_parses']}\n")

        lipid_time = comparison_results['lipid_parser']['avg_time_ms']
        shorthand_time = comparison_results['shorthand_parser']['avg_time_ms']
        speedup = shorthand_time / lipid_time if lipid_time > 0 else 0

        print(f"RegularParser:")
        print(f"  Total time:     {comparison_results['lipid_parser']['total_time_sec']:.3f} seconds")
        print(f"  Avg per lipid:  {lipid_time:.2f} ms\n")

        print(f"ShorthandParser:")
        print(f"  Total time:     {comparison_results['shorthand_parser']['total_time_sec']:.3f} seconds")
        print(f"  Avg per lipid:  {shorthand_time:.2f} ms\n")

        if lipid_time < shorthand_time:
            print(f"RegularParser is {speedup:.1f}x faster")
        else:
            print(f"ShorthandParser is {1/speedup:.1f}x faster")

    def check_dataset_file_with_column(self, filepath, column, verbose=False):
        """Test lipids from a specific column in a CSV/TSV file

        Args:
            filepath: Path to the data file
            column: Column index (0-indexed) to test
            verbose: Print each result

        Returns:
            dict with keys: total, parsed, failed, failures, successes
        """
        lipids = self.load_lipids_from_file(filepath, column=column)

        results = {
            'total': len(lipids),
            'parsed': 0,
            'failed': 0,
            'failures': [],
            'successes': []
        }

        for lipid in lipids:
            try:
                result = self.parser.parse(lipid, raise_error=False)
                if result is not None:
                    results['parsed'] += 1
                    results['successes'].append(lipid)
                    if verbose:
                        print(f"OK {lipid}")
                else:
                    results['failed'] += 1
                    results['failures'].append(lipid)
                    if verbose:
                        print(f"FAIL {lipid}")
            except Exception as e:
                results['failed'] += 1
                results['failures'].append(f"{lipid} (Error: {str(e)})")
                if verbose:
                    print(f"FAIL {lipid} - Exception: {e}")

        return results

    def test_all_datasets(self):
        """Test all dataset files in the datasets directory"""
        if not self.datasets_dir.exists():
            self.skipTest(f"Datasets directory not found: {self.datasets_dir}")

        dataset_files = list(self.datasets_dir.glob('*.txt')) + \
                       list(self.datasets_dir.glob('*.csv')) + \
                       list(self.datasets_dir.glob('*.tsv'))

        if not dataset_files:
            self.skipTest(f"No dataset files found in {self.datasets_dir}")

        for filepath in sorted(dataset_files):
            results = self.check_dataset_file(filepath, verbose=False)
            self.print_results(filepath, results)

            self.assertGreater(results['parsed'], 0,
                             f"Failed to parse any entries from {filepath.name}")



if __name__ == '__main__':
    # Examples:
    # python test_dataset.py                                    # Run all tests
    # python -m pytest test_dataset.py::TestDataset -v         # With pytest
    #
    # To test a specific file's column from command line:
    # python -c "from test_dataset import TestDataset; t = TestDataset(); t.setUp(); \
    #           results = t.check_dataset_file_with_column('datasets/shorthand-test.csv', column=4, verbose=True); \
    #           t.print_results('shorthand-test.csv', results)"

    unittest.main(verbosity=2)
