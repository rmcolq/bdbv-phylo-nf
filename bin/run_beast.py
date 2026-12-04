#!/usr/bin/env python3
"""BEAST runner — thin wrapper around BEAST 10.5.0's native multi-chain support.

BEAST handles multi-chain execution, convergence monitoring, and checkpointing
natively. This wrapper:
  1. Builds the BEAST command with appropriate flags
  2. Runs BEAST (which manages chains, convergence, checkpointing internally)
  3. Parses the convergence TSV output
  4. Reports convergence status in plain language

Usage:
    python bin/run_beast.py \
        --xml output/run.GTR_SG.mat.xml \
        --num-chains 4 \
        --outdir output/

    # Or from a config file:
    python bin/run_beast.py --config run_config.yaml
"""

import argparse
import subprocess
import sys
from datetime import datetime
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))

from beast_cmd import build_command


def parse_convergence_stdout(stdout_path):
    """Parse convergence diagnostics from BEAST's stdout log.

    BEAST prints a final summary block with lines like:
      max R-hat        4.2137    treeLength            below 1.01   poor
      min ESS          8         skygrid.logPopSize16  at least 200 poor
      ASDSF            0.1491    1527 clades           below 0.01   poor
    """
    result = {}
    with open(stdout_path) as f:
        for line in f:
            stripped = line.strip()
            # Parse the "statistic  value  of  wanted  assessment" table rows
            if stripped.startswith('min ESS'):
                parts = stripped.split()
                # min ESS  <value>  <parameter>  ...
                try:
                    result['min_ess'] = float(parts[2])
                    result['min_ess_param'] = parts[3] if len(parts) > 3 else 'unknown'
                except (IndexError, ValueError):
                    pass
            elif stripped.startswith('max R-hat'):
                parts = stripped.split()
                try:
                    result['max_rhat'] = float(parts[2])
                    result['max_rhat_param'] = parts[3] if len(parts) > 3 else 'unknown'
                except (IndexError, ValueError):
                    pass
            elif stripped.startswith('ASDSF'):
                parts = stripped.split()
                try:
                    result['asdsf'] = float(parts[1])
                except (IndexError, ValueError):
                    pass
            elif stripped.startswith('posterior R-hat'):
                parts = stripped.split()
                try:
                    result['posterior_rhat'] = float(parts[2])
                except (IndexError, ValueError):
                    pass
    return result


def assess_convergence(parsed):
    """Assess whether the run has converged based on parsed stdout diagnostics."""
    if not parsed:
        return {'converged': False, 'quality': 'unknown', 'issues': ['No convergence data found in BEAST output.']}

    min_ess = parsed.get('min_ess', 0)
    max_rhat = parsed.get('max_rhat', float('inf'))
    asdsf = parsed.get('asdsf', float('inf'))

    issues = []
    if min_ess < 200:
        param = parsed.get('min_ess_param', 'unknown')
        issues.append(f"Lowest ESS is {min_ess:.0f} ({param}) — needs >=200")
    if max_rhat != float('inf') and max_rhat > 1.05:
        param = parsed.get('max_rhat_param', 'unknown')
        issues.append(f"Highest R-hat is {max_rhat:.3f} ({param}) — needs <=1.05")
    if asdsf != float('inf') and asdsf > 0.05:
        issues.append(f"ASDSF is {asdsf:.4f} — needs <=0.05")

    good = not issues
    quality = 'good' if good else 'borderline' if min_ess >= 100 else 'poor'

    return {
        'converged': good,
        'quality': quality,
        'min_ess': min_ess,
        'max_rhat': max_rhat,
        'asdsf': asdsf,
        'issues': issues,
    }


def print_convergence_report(result):
    """Print a plain-language convergence report."""
    if result['converged']:
        print(f"\n  Convergence: GOOD")
        print(f"    Min ESS: {result['min_ess']:.0f} (threshold: 200)")
        print(f"    Max R-hat: {result['max_rhat']:.4f} (threshold: 1.05)")
        print(f"    ASDSF: {result['asdsf']:.4f} (threshold: 0.05)")
        print(f"    Auto-detected burnin: {result['burnin']}")
        print(f"    Your run has converged. Ready for postprocessing.")
    else:
        print(f"\n  Convergence: {'BORDERLINE' if result['quality'] == 'borderline' else 'NOT YET'}")
        for issue in result['issues']:
            print(f"    - {issue}")
        if result['quality'] == 'borderline':
            print(f"    Close to converging — consider running longer or adding chains.")
        else:
            print(f"    Needs more sampling. Options:")
            print(f"      1. Resume the run (BEAST will continue from checkpoint)")
            print(f"      2. Run additional chains")


def run_beast(xml_path, beast_config, outdir, prefix):
    """Run BEAST with native multi-chain and convergence monitoring.

    BEAST 10.5.0 handles everything internally:
    - Multiple chains via --chains N
    - Convergence checking via --convergence (diagnostics printed to stdout)
    - Checkpointing via --save_every
    - Chain output files are auto-named (prefix.chain1.log, etc.)
    """
    outdir = Path(outdir).resolve()
    outdir.mkdir(parents=True, exist_ok=True)
    xml_path = Path(xml_path).resolve()

    num_chains = beast_config.get('num_chains', 4)
    beast_jar = beast_config.get('beast_jar')

    cmd = build_command(
        'mcmc',
        beast_jar=beast_jar,
        xml_path=str(xml_path),
        seed=beast_config.get('seed'),
        chains=num_chains,
        chain_threads=beast_config.get('chain_threads'),
        threads=beast_config.get('threads'),
        convergence=beast_config.get('convergence', True),
        convergence_every=beast_config.get('convergence_every'),
        chain_length=beast_config.get('chain_length'),
        log_every=beast_config.get('log_every'),
        save_every=beast_config.get('save_every', beast_config.get('checkpoint_every')),
        output_dir=str(outdir),
        overwrite=beast_config.get('overwrite', False),
        beagle=beast_config.get('beagle'),
        extra_args=beast_config.get('extra_args', []),
    )

    cmd_str = ' '.join(str(a) for a in cmd)
    print(f"\nBEAST Run Configuration")
    print(f"  Chains: {num_chains}")
    print(f"  Chain length: {beast_config.get('chain_length', 'from XML'):,}" if isinstance(beast_config.get('chain_length'), int) else f"  Chain length: from XML")
    print(f"  Convergence monitoring: {'on' if beast_config.get('convergence', True) else 'off'}")
    print(f"  Output directory: {outdir}")
    print(f"\n  Command: {cmd_str}")
    print(f"\n  Started: {datetime.now().strftime('%Y-%m-%d %H:%M')}")
    print(f"{'='*60}")

    stdout_log = outdir / f'{prefix}.beast.stdout.log'
    with open(stdout_log, 'w') as log_f:
        result = subprocess.run(
            cmd,
            stdout=log_f,
            stderr=subprocess.STDOUT,
            cwd=str(outdir),
        )

    print(f"\n  Finished: {datetime.now().strftime('%Y-%m-%d %H:%M')}")
    print(f"  Exit code: {result.returncode}")
    print(f"  BEAST stdout log: {stdout_log}")

    if result.returncode != 0:
        print(f"\n  BEAST failed. Check the log for details:")
        print(f"    less {stdout_log}")
        return False, None

    # Parse convergence diagnostics from BEAST stdout
    if beast_config.get('convergence', True):
        print(f"\n  Reading convergence diagnostics from: {stdout_log}")
        parsed = parse_convergence_stdout(stdout_log)
        if parsed:
            conv_result = assess_convergence(parsed)
            print_convergence_report(conv_result)
            return conv_result['converged'], conv_result
        else:
            print(f"\n  No convergence diagnostics found in BEAST output.")
            print(f"  This may happen with very short chains. Check ESS during postprocessing.")
            return None, None
    else:
        print(f"\n  Convergence monitoring was disabled.")
        print(f"  ESS will be assessed during postprocessing.")
        return None, None


def main():
    parser = argparse.ArgumentParser(
        description='Run BEAST with native multi-chain and convergence monitoring.',
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument('--xml', required=True,
                        help='BEAST XML file to run')
    parser.add_argument('--outdir', required=True, type=Path,
                        help='Output directory')
    parser.add_argument('--prefix', required=True,
                        help='Output file prefix')

    parser.add_argument('--num-chains', type=int, default=4,
                        help='Number of independent chains (default: 4)')
    parser.add_argument('--chain-length', type=int, default=None,
                        help='Override XML chain length')
    parser.add_argument('--log-every', type=int, default=None,
                        help='Override XML log interval')
    parser.add_argument('--checkpoint-every', type=int, default=None,
                        help='Checkpoint/save frequency')
    parser.add_argument('--convergence-every', type=int, default=None,
                        help='Convergence check frequency')

    parser.add_argument('--beast-jar', default=None,
                        help='Path to beast.jar')
    parser.add_argument('--threads', type=int, default=None,
                        help='Max computational threads')
    parser.add_argument('--chain-threads', type=int, default=None,
                        help='Number of chains to run concurrently')
    parser.add_argument('--seed', type=int, default=None,
                        help='Random seed')

    parser.add_argument('--no-convergence', dest='convergence', action='store_false',
                        default=True, help='Disable convergence monitoring')
    parser.add_argument('--overwrite', action='store_true', default=False,
                        help='Allow overwriting existing output')

    args = parser.parse_args()

    beast_config = {
        'beast_jar': args.beast_jar,
        'num_chains': args.num_chains,
        'chain_length': args.chain_length,
        'log_every': args.log_every,
        'checkpoint_every': args.checkpoint_every,
        'convergence_every': args.convergence_every,
        'convergence': args.convergence,
        'overwrite': args.overwrite,
        'threads': args.threads,
        'chain_threads': args.chain_threads,
        'seed': args.seed,
        'extra_args': [],
        'beagle': None,
    }

    converged, result = run_beast(args.xml, beast_config, args.outdir, args.prefix)

    if converged is False:
        sys.exit(2)
    sys.exit(0)


if __name__ == '__main__':
    main()
