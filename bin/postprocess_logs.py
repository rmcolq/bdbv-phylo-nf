#!/usr/bin/env python3
"""Combine BEAST chain logs via LogCombiner, then compute ESS as a quality gate.

LogCombiner (from beast.jar) handles burnin removal and log combining.
This script wraps it and adds ESS computation for the quality report.

Usage:
    python bin/postprocess_logs.py \
        --logs run.chain1.log run.chain2.log \
        --burnin-percent 10 \
        --outdir output/ \
        --prefix analysis

    # Or with a single combined log (ESS-only mode):
    python bin/postprocess_logs.py \
        --combined output/analysis.combined.log \
        --outdir output/ \
        --prefix analysis
"""

import argparse
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))

from beast_cmd import build_command


def parse_log(path):
    """Parse a BEAST log file. Returns (header_list, rows_as_list_of_floats)."""
    headers = None
    rows = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            if headers is None:
                headers = line.split('\t')
                continue
            vals = line.split('\t')
            try:
                rows.append([float(v) for v in vals])
            except ValueError:
                continue
    return headers, rows


def compute_ess(values):
    """Compute effective sample size using initial positive sequence estimator.

    Uses Geyer (1992) initial positive sequence method, matching BEAST's
    LogAnalyser / Tracer implementation. Autocorrelations are summed in
    consecutive pairs; summation stops when a pair sum is negative.
    """
    n = len(values)
    if n < 10:
        return float(n)

    mean = sum(values) / n
    centered = [v - mean for v in values]

    var = sum(c * c for c in centered) / n
    if var == 0:
        return float(n)

    max_lag = min(n - 1, 2000)

    def autocorr(lag):
        return sum(centered[i] * centered[i + lag] for i in range(n - lag)) / (n * var)

    act = 0.0
    lag = 1
    while lag < max_lag:
        rho_odd = autocorr(lag)
        rho_even = autocorr(lag + 1) if lag + 1 < max_lag else 0.0
        pair_sum = rho_odd + rho_even
        if pair_sum < 0:
            break
        act += pair_sum
        lag += 2

    act = 1.0 + 2.0 * act
    if act < 1.0:
        act = 1.0

    return n / act


def run_logcombiner(log_files, output_path, burnin_percent, beast_jar=None):
    """Combine chain logs using BEAST's LogCombiner."""
    cmd = build_command(
        'logcombiner',
        beast_jar=beast_jar,
        input_files=log_files,
        output=str(output_path),
        burnin_percent=burnin_percent,
        renumber=True,
        trees=False,
    )
    cmd_str = ' '.join(str(a) for a in cmd)
    print(f"$ {cmd_str}")
    result = subprocess.run(cmd, capture_output=True, text=True)
    if result.returncode != 0:
        print(f"ERROR: LogCombiner failed (exit {result.returncode})", file=sys.stderr)
        if result.stderr:
            print(result.stderr, file=sys.stderr)
        sys.exit(1)
    print(f"Wrote {output_path}")


def compute_ess_report(combined_path, ess_path, min_ess):
    """Read a combined log and compute ESS for all parameters."""
    headers, rows = parse_log(combined_path)
    if headers is None or not rows:
        print(f"ERROR: no data in {combined_path}", file=sys.stderr)
        sys.exit(1)

    print(f"\nCombined log: {len(rows)} samples")

    KEY_PARAMS = {'posterior', 'likelihood', 'prior', 'treelength', 'clock.rate',
                  'growthrate', 'doublingtime', 'logistic.t50'}
    KEY_PREFIXES = ('treemodel.rootheight', 'skygrid.', 'skyline.',
                    'constant.popsize', 'exponential.popsize', 'logistic.popsize')

    def is_key_param(name):
        low = name.lower()
        if low in KEY_PARAMS:
            return True
        return any(low.startswith(p) for p in KEY_PREFIXES)

    ess_results = []
    for i, param in enumerate(headers):
        if param.lower() == 'state':
            continue
        values = [row[i] for row in rows]
        ess = compute_ess(values)
        ess_results.append((param, ess, min(values), max(values), is_key_param(param)))

    n_low = 0
    n_low_key = 0
    low_key_params = []
    with open(ess_path, 'w') as f:
        f.write(f'ESS Report\n')
        f.write(f'Combined samples: {len(rows)}\n')
        f.write(f'Min ESS threshold: {min_ess}\n')
        f.write(f'\n{"Parameter":<50} {"ESS":>10} {"Min":>15} {"Max":>15}  Key?\n')
        f.write('-' * 98 + '\n')
        for param, ess, lo, hi, is_key in ess_results:
            flag = ''
            if ess < min_ess:
                n_low += 1
                if is_key:
                    flag = ' *** KEY'
                    n_low_key += 1
                    low_key_params.append((param, ess))
                else:
                    flag = ' *'
            key_marker = '  Y' if is_key else ''
            f.write(f'{param:<50} {ess:>10.1f} {lo:>15.6g} {hi:>15.6g}{key_marker}{flag}\n')

        f.write(f'\n{n_low} parameter(s) below ESS {min_ess}')
        if n_low_key:
            f.write(f' ({n_low_key} key)')
        f.write('\n')
    print(f"Wrote {ess_path}")

    print(f"\nESS summary:")
    for param, ess, lo, hi, is_key in ess_results:
        if ess < min_ess:
            tag = " [KEY]" if is_key else ""
            print(f"  WARNING: {param} ESS = {ess:.1f} (< {min_ess}){tag}")
    if n_low == 0:
        print(f"  All parameters have ESS >= {min_ess}")
    else:
        print(f"  {n_low} parameter(s) with ESS < {min_ess}")

    return n_low_key, low_key_params


def run_loganalyser(log_path, output_path, burnin=0, beast_jar=None):
    """Run BEAST's LogAnalyser and return parsed results."""
    cmd = build_command(
        'loganalyser',
        beast_jar=beast_jar,
        input_file=str(log_path),
        output=str(output_path),
        burnin=burnin,
        hpd=True,
        ess=True,
    )
    cmd_str = ' '.join(str(a) for a in cmd)
    print(f"$ {cmd_str}")
    result = subprocess.run(cmd, capture_output=True, text=True)
    if result.returncode != 0:
        print(f"WARNING: LogAnalyser failed (exit {result.returncode})", file=sys.stderr)
        if result.stderr:
            print(result.stderr, file=sys.stderr)
        return None
    return parse_loganalyser_output(output_path)


def parse_loganalyser_output(path):
    """Parse LogAnalyser TSV output into a dict of {param: {mean, ess, ...}}."""
    results = {}
    with open(path) as f:
        header = None
        for line in f:
            line = line.strip()
            if not line or line.startswith('Loading') or line.startswith('burnIn'):
                continue
            if line.startswith('statistic'):
                header = line.split('\t')
                continue
            if header is None:
                continue
            parts = line.rstrip(' *').split('\t')
            if len(parts) < 2:
                continue
            param = parts[0]
            row = {}
            for i, col in enumerate(header[1:], 1):
                if i < len(parts):
                    try:
                        row[col] = float(parts[i])
                    except ValueError:
                        pass
            results[param] = row
    return results


def compare_ess(python_ess, loganalyser_results, report_path):
    """Compare Python ESS vs LogAnalyser ESS and write a comparison report."""
    py_map = {param: ess for param, ess, _, _, _ in python_ess}

    lines = []
    lines.append(f'{"Parameter":<50} {"Python ESS":>12} {"LogAnalyser":>12} {"Diff":>8}')
    lines.append('-' * 86)

    max_diff = 0.0
    for param in sorted(py_map.keys()):
        py_val = py_map[param]
        la_row = loganalyser_results.get(param, {})
        la_val = la_row.get('ESS')
        if la_val is not None:
            diff = abs(py_val - la_val)
            max_diff = max(max_diff, diff)
            lines.append(f'{param:<50} {py_val:>12.1f} {la_val:>12.1f} {diff:>8.1f}')
        else:
            lines.append(f'{param:<50} {py_val:>12.1f} {"N/A":>12}')

    lines.append(f'\nMax absolute ESS difference: {max_diff:.1f}')

    report = '\n'.join(lines)
    with open(report_path, 'w') as f:
        f.write(report + '\n')
    print(f"Wrote {report_path}")
    return max_diff


def main():
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)

    input_group = parser.add_mutually_exclusive_group(required=True)
    input_group.add_argument('--logs', nargs='+',
                             help='BEAST .log files to combine via LogCombiner')
    input_group.add_argument('--combined', type=Path,
                             help='Already-combined log (skip LogCombiner, ESS only)')

    parser.add_argument('--burnin-percent', type=int, default=10,
                        help='Burnin percentage for LogCombiner (default: 10)')
    parser.add_argument('--outdir', required=True, type=Path,
                        help='Output directory')
    parser.add_argument('--prefix', required=True,
                        help='Output file prefix')
    parser.add_argument('--min-ess', type=float, default=200,
                        help='Minimum acceptable ESS (default: 200)')
    parser.add_argument('--beast-jar', default=None,
                        help='Path to beast.jar')
    parser.add_argument('--loganalyser', action='store_true',
                        help='Cross-check ESS with BEAST LogAnalyser')
    args = parser.parse_args()

    args.outdir.mkdir(parents=True, exist_ok=True)

    if args.combined:
        combined_path = args.combined
    else:
        combined_path = args.outdir / f'{args.prefix}.combined.log'
        print(f"Combining {len(args.logs)} log file(s) with LogCombiner")
        print(f"  Burnin: {args.burnin_percent}%")
        for lf in args.logs:
            print(f"  {lf}")
        run_logcombiner(args.logs, combined_path, args.burnin_percent, args.beast_jar)

    ess_path = args.outdir / f'{args.prefix}.ess_report.txt'
    n_low_key, low_key_params = compute_ess_report(combined_path, ess_path, args.min_ess)

    if args.loganalyser:
        print(f"\nCross-checking with BEAST LogAnalyser...")
        la_output = args.outdir / f'{args.prefix}.loganalyser.txt'
        la_results = run_loganalyser(combined_path, la_output,
                                     burnin=0, beast_jar=args.beast_jar)
        if la_results:
            headers, rows = parse_log(combined_path)
            python_ess = []
            for i, param in enumerate(headers):
                if param.lower() == 'state':
                    continue
                values = [row[i] for row in rows]
                ess = compute_ess(values)
                python_ess.append((param, ess, min(values), max(values), False))
            compare_path = args.outdir / f'{args.prefix}.ess_comparison.txt'
            max_diff = compare_ess(python_ess, la_results, compare_path)
            print(f"  Max ESS difference (Python vs LogAnalyser): {max_diff:.1f}")
        else:
            print("  LogAnalyser failed — skipping cross-check")

    if n_low_key > 0:
        print(f"\nERROR: {n_low_key} key parameter(s) have ESS < {args.min_ess}:")
        for param, ess in low_key_params:
            print(f"  {param}: {ess:.1f}")
        print(f"\nRun more chains or increase chain length, then re-run postprocessing.")
        print(f"See {ess_path} for full report.")
        sys.exit(2)


if __name__ == '__main__':
    main()
