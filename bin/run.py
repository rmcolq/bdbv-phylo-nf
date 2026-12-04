#!/usr/bin/env python3
"""BEAST phylodynamics pipeline: XML generation → validation → BEAST run → postprocessing.

Usage with config file (recommended):
    python bin/run.py --config run_config.yaml

Usage with command-line flags:
    python bin/run.py \
        --alignment /path/to/final.aln \
        --outdir output/20261106 \
        --prefix BDBV2026.drc \
        --model skygrid --mat \
        --anchor-date 2025-11-08

Postprocess existing BEAST output:
    python bin/run.py \
        --beast-dir /path/to/beast/output \
        --outdir output/20261106 \
        --prefix BDBV2026.drc \
        --skip-to postprocess_logs
"""

import argparse
import subprocess
import sys
from datetime import datetime
from pathlib import Path

SCRIPTS_DIR = Path(__file__).parent
PYTHON = sys.executable

STEPS = [
    'generate_xmls',
    'validate_xml',
    'run_beast',
    'postprocess_logs',
    'reconstruct_ne',
    'postprocess_trees',
    'generate_figures',
    'generate_report',
]

NE_MODELS = {'skygrid', 'exponential', 'logistic', 'constant'}


def run_cmd(cmd, description=None, allow_exit_2=False):
    if description:
        print(f"\n{'='*60}")
        print(f"  {description}")
        print(f"{'='*60}")
    print(f"$ {cmd}\n")
    result = subprocess.run(cmd, shell=True)
    if result.returncode == 2 and allow_exit_2:
        return 2
    if result.returncode != 0:
        print(f"\nERROR: command failed with return code {result.returncode}")
        sys.exit(1)
    return 0


def count_sequences(fasta_path):
    count = 0
    with open(fasta_path) as f:
        for line in f:
            if line.startswith('>'):
                count += 1
    return count


def should_run(step, skip_to, stop_after):
    idx = STEPS.index(step)
    if skip_to:
        skip_idx = STEPS.index(skip_to)
        if idx < skip_idx:
            return False
    if stop_after:
        stop_idx = STEPS.index(stop_after)
        if idx > stop_idx:
            return False
    return True


def burnin_fraction_to_percent(fraction):
    """Convert a burnin fraction (0.0–1.0) to an integer percentage for LogCombiner."""
    return int(round(fraction * 100))


def model_tag(model):
    return {'constant': 'GTR_CS', 'exponential': 'GTR_EGC',
            'logistic': 'GTR_LGC', 'skygrid': 'GTR_SG'}.get(model, 'GTR_SG')


def build_xml_path(outdir, beast_prefix, model, mat):
    mat_tag = '.mat' if mat else ''
    return outdir / f'{beast_prefix}.{model_tag(model)}{mat_tag}.xml'


def build_beast_output_paths(outdir, beast_prefix, mat, num_chains):
    """Return explicit lists of BEAST log and tree files.

    BEAST names output as {beast_prefix}.mat.log (single chain) or
    {beast_prefix}.mat.chain{i}.log (multi-chain). The .mat tag always
    comes before the .chain suffix.
    """
    mat_tag = '.mat' if mat else ''
    if num_chains <= 1:
        log_files = [outdir / f'{beast_prefix}{mat_tag}.log']
        tree_files = [outdir / f'{beast_prefix}{mat_tag}.trees']
    else:
        log_files = [outdir / f'{beast_prefix}{mat_tag}.chain{i}.log'
                     for i in range(1, num_chains + 1)]
        tree_files = [outdir / f'{beast_prefix}{mat_tag}.chain{i}.trees'
                      for i in range(1, num_chains + 1)]
    return log_files, tree_files


def find_xml_in_outdir(outdir, prefix):
    """Fallback: find XML when skipping to a later step (no generated_xml in memory)."""
    candidates = sorted(outdir.glob(f'{prefix}*.xml'))
    candidates = [f for f in candidates if 'chain' not in f.name]
    return candidates[0] if candidates else None


def main():
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)

    parser.add_argument('--config', default=None,
                        help='YAML config file (recommended — see run_config.example.yaml)')

    parser.add_argument('--alignment', default=None,
                        help='Final alignment from pipeline 1 (required for step 1)')
    parser.add_argument('--beast-dir', default=None,
                        help='Directory with BEAST output logs/trees (for postprocessing)')
    parser.add_argument('--outdir', required=False, type=Path, default=None,
                        help='Output directory')
    parser.add_argument('--prefix', required=False, default=None,
                        help='Output file prefix')

    parser.add_argument('--model', default=None,
                        choices=['constant', 'exponential', 'logistic', 'skygrid'],
                        help='Population size model (default: skygrid)')
    parser.add_argument('--mat', action='store_true', default=None,
                        help='Enable mutation-annotated tree (default)')
    parser.add_argument('--no-mat', dest='mat', action='store_false',
                        help='Disable mutation-annotated tree')
    parser.add_argument('--template', default=None,
                        help='Explicit BEAST XML template (overrides --model)')
    parser.add_argument('--anchor-date', default=None, help='SkyGrid anchor date (YYYY-MM-DD)')
    parser.add_argument('--grid-interval-days', type=int, default=None,
                        help='SkyGrid grid interval in days (default: 7)')
    parser.add_argument('--chain-length', type=int, default=None,
                        help='MCMC chain length (default: 500M)')
    parser.add_argument('--log-every', type=int, default=None,
                        help='Log sampling interval (default: 50000)')

    parser.add_argument('--num-chains', type=int, default=None,
                        help='Number of BEAST chains (default: 4)')
    parser.add_argument('--checkpoint-every', type=int, default=None,
                        help='Checkpoint/save frequency (default: 50M)')

    parser.add_argument('--burnin', type=float, default=None,
                        help='Burnin fraction 0.0–1.0 (default: 0.1)')
    parser.add_argument('--resample', type=int, default=None,
                        help='Target tree count after resampling (default: 1000)')
    parser.add_argument('--min-ess', type=float, default=None,
                        help='Minimum acceptable ESS (default: 200)')
    parser.add_argument('--force-low-ess', action='store_true', default=False,
                        help='Continue past ESS check even if key parameters are below threshold')

    parser.add_argument('--tree-target', default=None,
                        choices=['hipstr', 'hpd', 'kde'],
                        help='TreeAnnotator target tree type (default: hipstr)')
    parser.add_argument('--heights', default=None,
                        choices=['mean', 'median', 'ca'],
                        help='TreeAnnotator node heights method (default: median)')

    parser.add_argument('--ne-bins', type=int, default=100,
                        help='Number of time bins for Ne reconstruction (default: 100)')
    parser.add_argument('--age-of-youngest', type=float, default=None,
                        help='Youngest tip date as decimal year (auto-detected from XML metadata if omitted)')

    parser.add_argument('--beast-jar', default=None,
                        help='Path to beast.jar')

    parser.add_argument('--skip-to', choices=STEPS, default=None,
                        help='Skip to this step')
    parser.add_argument('--stop-after', choices=STEPS, default=None,
                        help='Stop after this step')

    cli_args = parser.parse_args()

    # ── Load config if provided ──────────────────────────────────
    sys.path.insert(0, str(SCRIPTS_DIR))
    from config import RunConfig, write_manifest, BEAST_JAR

    config = None
    if cli_args.config:
        config = RunConfig.from_yaml(cli_args.config)

    if config is None:
        config = RunConfig()

    # CLI overrides config (applied before validation)
    if cli_args.alignment is not None:
        config.alignment = cli_args.alignment
    if cli_args.outdir is not None:
        config.outdir = str(cli_args.outdir)
    if cli_args.prefix is not None:
        config.prefix = cli_args.prefix
    if cli_args.model is not None:
        config.model = cli_args.model
    if cli_args.mat is not None:
        config.mat = cli_args.mat
    if cli_args.template is not None:
        config.template = cli_args.template
    if cli_args.anchor_date is not None:
        config.anchor_date = cli_args.anchor_date
        config.skygrid.anchor_date = cli_args.anchor_date
    if cli_args.grid_interval_days is not None:
        config.skygrid.grid_interval_days = cli_args.grid_interval_days
    if cli_args.chain_length is not None:
        config.beast.chain_length = cli_args.chain_length
    if cli_args.log_every is not None:
        config.beast.log_every = cli_args.log_every
    if cli_args.num_chains is not None:
        config.beast.num_chains = cli_args.num_chains
    if cli_args.checkpoint_every is not None:
        config.beast.checkpoint_every = cli_args.checkpoint_every
    if cli_args.burnin is not None:
        config.postprocess.burnin = cli_args.burnin
    if cli_args.resample is not None:
        config.postprocess.resample = cli_args.resample
    if cli_args.min_ess is not None:
        config.convergence.min_ess = cli_args.min_ess
    if cli_args.force_low_ess:
        config.postprocess.force_low_ess = True
    if cli_args.tree_target is not None:
        config.postprocess.treeannotator.target = cli_args.tree_target
    if cli_args.heights is not None:
        config.postprocess.treeannotator.heights = cli_args.heights
    if cli_args.beast_jar is not None:
        config.beast.beast_jar = cli_args.beast_jar

    beast_dir = Path(cli_args.beast_dir) if cli_args.beast_dir else None
    ne_bins = cli_args.ne_bins
    skip_to = cli_args.skip_to
    stop_after = cli_args.stop_after

    # ── Validate (after CLI overrides) ───────────────────────────
    config_errors = config.validate()
    if config_errors:
        sys.exit(1)

    # ── Resolve paths ────────────────────────────────────────────
    outdir = Path(config.outdir)
    if not config.prefix:
        print("ERROR: --prefix is required (or set 'prefix' in config)", file=sys.stderr)
        sys.exit(1)

    outdir.mkdir(parents=True, exist_ok=True)
    beast_jar = config.beast.beast_jar
    burnin_percent = burnin_fraction_to_percent(config.postprocess.burnin)

    # Compute beast_prefix (used for explicit file paths across all steps)
    n = count_sequences(config.alignment) if config.alignment else None
    beast_prefix = f'{config.prefix}.n{n}' if n else None

    # ── Write manifest ───────────────────────────────────────────
    if cli_args.config:
        write_manifest(config, outdir)

    # ── Banner ───────────────────────────────────────────────────
    print(f"Pipeline part 2: BEAST phylodynamics")
    print(f"Output: {outdir}")
    print(f"Prefix: {config.prefix}")
    print(f"Model:  {config.model} {'+ MAT' if config.mat else ''}")
    if cli_args.config:
        print(f"Config: {cli_args.config}")
    if skip_to:
        print(f"Skipping to: {skip_to}")
    if stop_after:
        print(f"Stopping after: {stop_after}")
    print()

    # ------------------------------------------------------------------
    # Step 1: Generate BEAST XML
    # ------------------------------------------------------------------
    generated_xml = None
    if should_run('generate_xmls', skip_to, stop_after):
        print(f"\n── Step 1: Generate BEAST XML ── [{datetime.now().strftime('%H:%M:%S')}]")

        if not config.alignment or not beast_prefix:
            print("  ERROR: --alignment required for XML generation", file=sys.stderr)
            sys.exit(1)

        xml_script = SCRIPTS_DIR / 'generate_beast_xml.py'
        cmd = (
            f'{PYTHON} {xml_script}'
            f' -a {config.alignment}'
            f' -o {outdir}'
            f' -p {beast_prefix}'
            f' --model {config.model}'
            f' {"--mat" if config.mat else "--no-mat"}'
            f' --chain-length {config.beast.chain_length}'
            f' --log-every {config.beast.log_every}'
        )
        if config.template:
            cmd += f' --template {config.template}'
        if config.anchor_date:
            cmd += f' --anchor-date {config.anchor_date}'
        if config.skygrid.grid_interval_days != 7:
            cmd += f' --grid-interval-days {config.skygrid.grid_interval_days}'

        run_cmd(cmd, f'Generating BEAST XML ({config.model}{"+ MAT" if config.mat else ""}, n={n})')

        generated_xml = build_xml_path(outdir, beast_prefix, config.model, config.mat)

    # ------------------------------------------------------------------
    # Step 2: Validate XML
    # ------------------------------------------------------------------
    if should_run('validate_xml', skip_to, stop_after):
        print(f"\n── Step 2: Validate XML ── [{datetime.now().strftime('%H:%M:%S')}]")

        xml_to_validate = generated_xml or find_xml_in_outdir(outdir, config.prefix)

        if xml_to_validate:
            validate_script = SCRIPTS_DIR / 'validate_xml.py'
            cmd = f'{PYTHON} {validate_script} {xml_to_validate}'
            if config.alignment:
                cmd += f' --alignment {config.alignment}'
            run_cmd(cmd, f'Pre-flight validation: {xml_to_validate.name}')
        else:
            print("  No XML files found to validate, skipping")

    # ------------------------------------------------------------------
    # Step 3: Run BEAST
    # ------------------------------------------------------------------
    if should_run('run_beast', skip_to, stop_after):
        print(f"\n── Step 3: Run BEAST ── [{datetime.now().strftime('%H:%M:%S')}]")

        xml_to_run = generated_xml or find_xml_in_outdir(outdir, config.prefix)

        if not xml_to_run:
            print("  ERROR: No BEAST XML found to run.", file=sys.stderr)
            print("  Either generate XMLs first (step 1) or provide --beast-dir to skip to postprocessing.",
                  file=sys.stderr)
            sys.exit(1)

        beast_runner = SCRIPTS_DIR / 'run_beast.py'
        cmd = (
            f'{PYTHON} {beast_runner}'
            f' --xml {xml_to_run}'
            f' --outdir {outdir}'
            f' --prefix {config.prefix}'
            f' --num-chains {config.beast.num_chains}'
        )
        if config.beast.chain_length:
            cmd += f' --chain-length {config.beast.chain_length}'
        if config.beast.checkpoint_every:
            cmd += f' --checkpoint-every {config.beast.checkpoint_every}'
        if config.beast.convergence_every:
            cmd += f' --convergence-every {config.beast.convergence_every}'
        if beast_jar:
            cmd += f' --beast-jar {beast_jar}'
        if config.beast.threads:
            cmd += f' --threads {config.beast.threads}'
        if config.beast.chain_threads:
            cmd += f' --chain-threads {config.beast.chain_threads}'
        if config.beast.seeds:
            cmd += f' --seed {config.beast.seeds[0]}'
        if not config.beast.convergence:
            cmd += ' --no-convergence'
        if config.beast.overwrite:
            cmd += ' --overwrite'

        rc = run_cmd(cmd, f'Running BEAST ({config.beast.num_chains} chains)',
                     allow_exit_2=True)
        if rc == 2:
            print("\n  BEAST completed but not all parameters converged.")
            print("  Continuing to postprocessing — review ESS in the results.")

    # ------------------------------------------------------------------
    # Step 4: Postprocess logs (LogCombiner + ESS)
    # ------------------------------------------------------------------
    if should_run('postprocess_logs', skip_to, stop_after):
        print(f"\n── Step 4: Postprocess logs ── [{datetime.now().strftime('%H:%M:%S')}]")

        log_dir = beast_dir or outdir
        if beast_prefix:
            log_files, _ = build_beast_output_paths(
                log_dir, beast_prefix, config.mat, config.beast.num_chains)
            log_files = [f for f in log_files if f.exists()]
        else:
            log_files = sorted(f for f in log_dir.glob('*.log')
                               if not any(f.name.endswith(s) for s in (
                                   '.rates.log', '.ess_report.txt', '.combined.log',
                                   '.convergence.log', '.convergence.tsv',
                                   '.stdout.log', '.beast.stdout.log')))

        if not log_files:
            print("  No .log files found, skipping")
        else:
            log_script = SCRIPTS_DIR / 'postprocess_logs.py'
            logs_arg = ' '.join(str(f) for f in log_files)
            cmd = (
                f'{PYTHON} {log_script}'
                f' --logs {logs_arg}'
                f' --burnin-percent {burnin_percent}'
                f' --outdir {outdir}'
                f' --prefix {config.prefix}'
                f' --min-ess {config.convergence.min_ess}'
            )
            if beast_jar:
                cmd += f' --beast-jar {beast_jar}'

            rc = run_cmd(
                cmd,
                f'Combining {len(log_files)} log file(s) (burnin {burnin_percent}%)',
                allow_exit_2=True,
            )
            if rc == 2:
                if config.postprocess.force_low_ess:
                    print("\n  --force-low-ess: continuing despite low ESS")
                else:
                    print("\n  Some key parameters have low ESS.")
                    print("  What to do:")
                    print("    1. Run more BEAST chains, then re-run postprocessing")
                    print("    2. Set force_low_ess: true in config (or --force-low-ess)")
                    print(f"    3. Re-enter at step 6: --skip-to postprocess_trees --force-low-ess")
                    sys.exit(2)

    # ------------------------------------------------------------------
    # Step 5: Ne reconstruction (model-aware)
    # ------------------------------------------------------------------
    if should_run('reconstruct_ne', skip_to, stop_after):
        print(f"\n── Step 5: Ne reconstruction ── [{datetime.now().strftime('%H:%M:%S')}]")

        combined_log = outdir / f'{config.prefix}.combined.log'
        if not combined_log.exists():
            print(f"  No combined log found at {combined_log}, skipping")
        elif config.model == 'constant':
            print("  Constant-size model — Ne is a single parameter, no trajectory to reconstruct.")
            print("  Ne estimate will be in the ESS report (constant.popSize).")
        else:
            tracer_script = SCRIPTS_DIR / 'tracer_cli.py'
            ne_tsv = outdir / f'{config.prefix}.ne_trajectory.tsv'
            ne_plot = outdir / f'{config.prefix}.ne_trajectory.png'

            xml_file = generated_xml or find_xml_in_outdir(outdir, config.prefix)

            # Determine youngest tip date: CLI arg > meta.json > XML parsing
            age_of_youngest = cli_args.age_of_youngest
            if age_of_youngest is None and xml_file:
                meta_path = Path(xml_file).with_suffix('.meta.json')
                if meta_path.exists():
                    import json
                    with open(meta_path) as mf:
                        meta = json.load(mf)
                    age_of_youngest = meta.get('youngest_tip')

            xml_flag = f' --xml {xml_file}' if xml_file else ''

            if config.model == 'skygrid':
                if age_of_youngest is None:
                    print("  ERROR: could not determine youngest tip date for Ne reconstruction.",
                          file=sys.stderr)
                    print("  Re-run XML generation to create .meta.json.", file=sys.stderr)
                    sys.exit(1)

                cmd = (
                    f'{PYTHON} {tracer_script} skygrid'
                    f' --log {combined_log}'
                    f' --burnin 0'
                    f'{xml_flag}'
                    f' --age-of-youngest {age_of_youngest}'
                    f' -o {ne_tsv}'
                    f' --plot {ne_plot}'
                )
                run_cmd(cmd, 'Reconstructing Ne trajectory (SkyGrid)')

            elif config.model == 'exponential':
                cmd = (
                    f'{PYTHON} {tracer_script} exponential'
                    f' --log {combined_log}'
                    f' --burnin 0'
                    f'{xml_flag}'
                    f' --bins {ne_bins}'
                    f' -o {ne_tsv}'
                    f' --plot {ne_plot}'
                )
                if age_of_youngest is not None:
                    cmd += f' --age-of-youngest {age_of_youngest}'
                run_cmd(cmd, 'Reconstructing Ne trajectory (Exponential Growth)')

            elif config.model == 'logistic':
                cmd = (
                    f'{PYTHON} {tracer_script} logistic'
                    f' --log {combined_log}'
                    f' --burnin 0'
                    f'{xml_flag}'
                    f' --bins {ne_bins}'
                    f' -o {ne_tsv}'
                    f' --plot {ne_plot}'
                )
                if age_of_youngest is not None:
                    cmd += f' --age-of-youngest {age_of_youngest}'
                run_cmd(cmd, 'Reconstructing Ne trajectory (Logistic Growth)')

    # ------------------------------------------------------------------
    # Step 6: Postprocess trees (LogCombiner + TreeAnnotator)
    # ------------------------------------------------------------------
    if should_run('postprocess_trees', skip_to, stop_after):
        print(f"\n── Step 6: Postprocess trees ── [{datetime.now().strftime('%H:%M:%S')}]")

        tree_dir = beast_dir or outdir
        if beast_prefix:
            _, tree_files = build_beast_output_paths(
                tree_dir, beast_prefix, config.mat, config.beast.num_chains)
            tree_files = [f for f in tree_files if f.exists()]
        else:
            tree_files = sorted(f for f in tree_dir.glob('*.trees')
                                if not any(s in f.name for s in (
                                    'combined', 'burninRemoved', 'resampled',
                                    'history', 'default', 'empirical')))

        if not tree_files:
            print("  No .trees files found, skipping")
        else:
            trees_script = SCRIPTS_DIR / 'postprocess_trees.py'
            trees_arg = ' '.join(str(f) for f in tree_files)

            ta = config.postprocess.treeannotator
            cmd = (
                f'{PYTHON} {trees_script}'
                f' --trees {trees_arg}'
                f' --burnin-percent {burnin_percent}'
                f' --outdir {outdir}'
                f' --prefix {config.prefix}'
                f' --target {ta.target}'
            )
            if config.postprocess.resample_enabled and config.postprocess.resample:
                cmd += f' --resample {config.postprocess.resample}'
            if ta.hpd:
                cmd += ' --hpd'
            if ta.kde:
                cmd += ' --kde'
            cmd += f' --heights {ta.heights}'
            if beast_jar:
                cmd += f' --beast-jar {beast_jar}'

            run_cmd(cmd, f'Combining {len(tree_files)} tree file(s) (burnin {burnin_percent}%)')

    # ------------------------------------------------------------------
    # Step 7: Generate figures (TODO)
    # ------------------------------------------------------------------
    if should_run('generate_figures', skip_to, stop_after):
        print(f"\n── Step 7: Generate figures ── [{datetime.now().strftime('%H:%M:%S')}]")
        print("  TODO: figure generation not yet implemented")

    # ------------------------------------------------------------------
    # Step 8: Generate report (TODO)
    # ------------------------------------------------------------------
    if should_run('generate_report', skip_to, stop_after):
        print(f"\n── Step 8: Generate report ── [{datetime.now().strftime('%H:%M:%S')}]")
        print("  TODO: report generation not yet implemented")

    # ------------------------------------------------------------------
    # Summary
    # ------------------------------------------------------------------
    print(f"\n{'='*60}")
    print(f"  Pipeline complete")
    print(f"{'='*60}")
    print(f"Output directory: {outdir}")
    for f in sorted(outdir.iterdir()):
        if f.is_file():
            print(f"  {f.name}")


if __name__ == '__main__':
    main()
