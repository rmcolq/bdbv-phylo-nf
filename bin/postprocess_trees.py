#!/usr/bin/env python3
"""Combine BEAST .trees files via LogCombiner and generate MCC tree via TreeAnnotator.

Uses BEAST's own LogCombiner (with -t flag) for burnin removal and tree combining,
and TreeAnnotator for MCC tree generation. The same burnin percentage used for logs
should be passed here for consistency.

Usage:
    python bin/postprocess_trees.py \
        --trees run.chain1.trees run.chain2.trees \
        --burnin-percent 10 \
        --outdir output/ \
        --prefix analysis

    # With TreeAnnotator options:
    python bin/postprocess_trees.py \
        --trees run.chain1.trees run.chain2.trees \
        --burnin-percent 10 \
        --outdir output/ \
        --prefix analysis \
        --target hipstr \
        --heights ca
"""

import argparse
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))

from beast_cmd import build_command


def run_logcombiner_trees(tree_files, output_path, burnin_percent,
                          resample=None, beast_jar=None):
    """Combine tree files using LogCombiner with -t flag."""
    cmd = build_command(
        'logcombiner',
        beast_jar=beast_jar,
        input_files=tree_files,
        output=str(output_path),
        burnin_percent=burnin_percent,
        resample=resample,
        renumber=True,
        trees=True,
    )
    cmd_str = ' '.join(str(a) for a in cmd)
    print(f"$ {cmd_str}")
    result = subprocess.run(cmd, capture_output=True, text=True)
    if result.returncode != 0:
        print(f"ERROR: LogCombiner (trees) failed (exit {result.returncode})", file=sys.stderr)
        if result.stderr:
            print(result.stderr, file=sys.stderr)
        sys.exit(1)
    print(f"Wrote {output_path}")


def run_treeannotator(input_trees, output_tree, target='hipstr',
                      hpd=False, kde=False, heights='median',
                      burnin_trees=None, beast_jar=None):
    """Generate MCC tree using TreeAnnotator."""
    cmd = build_command(
        'treeannotator',
        beast_jar=beast_jar,
        input_trees=str(input_trees),
        output=str(output_tree),
        target=target,
        hpd=hpd,
        kde=kde,
        heights=heights,
        burnin_trees=burnin_trees,
    )
    cmd_str = ' '.join(str(a) for a in cmd)
    print(f"$ {cmd_str}")
    result = subprocess.run(cmd, capture_output=True, text=True)
    if result.returncode != 0:
        print(f"WARNING: TreeAnnotator failed (exit {result.returncode})", file=sys.stderr)
        if result.stderr:
            print(result.stderr, file=sys.stderr)
        return False
    print(f"Wrote {output_tree}")
    return True


def main():
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--trees', nargs='+', required=True,
                        help='BEAST .trees files to combine')
    parser.add_argument('--burnin-percent', type=int, default=10,
                        help='Burnin percentage for LogCombiner (default: 10)')
    parser.add_argument('--resample', type=int, default=None,
                        help='Resample to this many trees (default: no resampling)')
    parser.add_argument('--outdir', required=True, type=Path,
                        help='Output directory')
    parser.add_argument('--prefix', required=True,
                        help='Output file prefix')

    parser.add_argument('--target', default='hipstr',
                        choices=['hipstr', 'hpd', 'kde'],
                        help='TreeAnnotator target tree type (default: hipstr)')
    parser.add_argument('--hpd', action='store_true',
                        help='Enable 2D HPD regions')
    parser.add_argument('--kde', action='store_true',
                        help='Enable KDE regions')
    parser.add_argument('--heights', default='median',
                        choices=['mean', 'median', 'ca'],
                        help='Node heights method (default: median)')

    parser.add_argument('--beast-jar', default=None,
                        help='Path to beast.jar')
    parser.add_argument('--skip-mcc', action='store_true',
                        help='Skip MCC tree generation')
    args = parser.parse_args()

    args.outdir.mkdir(parents=True, exist_ok=True)

    # Step 1: Combine trees with LogCombiner (burnin removal + optional resample)
    combined_path = args.outdir / f'{args.prefix}.combined.trees'
    print(f"Combining {len(args.trees)} tree file(s) with LogCombiner")
    print(f"  Burnin: {args.burnin_percent}%")
    if args.resample:
        print(f"  Resample: {args.resample}")
    for tf in args.trees:
        print(f"  {tf}")

    run_logcombiner_trees(
        args.trees, combined_path, args.burnin_percent,
        resample=args.resample, beast_jar=args.beast_jar,
    )

    # Step 2: Generate MCC tree with TreeAnnotator
    if not args.skip_mcc:
        mcc_path = args.outdir / f'{args.prefix}.{args.target}.tree'
        print(f"\nRunning TreeAnnotator (target={args.target})...")
        run_treeannotator(
            combined_path, mcc_path,
            target=args.target, hpd=args.hpd, kde=args.kde,
            heights=args.heights, beast_jar=args.beast_jar,
        )


if __name__ == '__main__':
    main()
