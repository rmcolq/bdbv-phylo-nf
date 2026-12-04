#!/usr/bin/env python3
"""Modular BEAST command builder.

Each function builds a command-line invocation for a specific BEAST mode.
Add new modes by adding a new function and decorating with @register.

Usage:
    from beast_cmd import build_command

    # Multi-chain BEAST run with native convergence:
    args = build_command('mcmc', xml_path='run.xml', seed=42, chains=4)
    # → ['java', '-jar', '/usr/.../beast.jar', '--seed', '42',
    #    '--chains', '4', '--convergence', 'run.xml']

    # Resume from checkpoint:
    args = build_command('resume', xml_path='run.xml')

    # Combine logs with LogCombiner:
    args = build_command('logcombiner', prefix='run', output='combined.log',
    #                     burnin_percent=10)

    # TreeAnnotator MCC tree:
    args = build_command('treeannotator', input_trees='combined.trees',
    #                     output='mcc.tree', target='hipstr')
"""

from pathlib import Path

import shutil

DEFAULT_BEAST_JAR = None
DEFAULT_BEAST_HOME = None


def _discover_beast_home():
    """Find BEAST installation from PATH."""
    beast = shutil.which('beast')
    if beast:
        # beast wrapper lives in $BEAST_HOME/bin/beast
        beast_bin = Path(beast).resolve()
        if beast_bin.parent.name == 'bin':
            return str(beast_bin.parent.parent)
    return None


def _discover_beast_jar():
    """Find beast.jar from PATH."""
    home = _discover_beast_home()
    if home:
        jar = Path(home) / 'lib' / 'beast.jar'
        if jar.exists():
            return str(jar)
    return None


# ── Registry ─────────────────────────────────────────────────────────

COMMANDS = {}


def register(name, description):
    """Register a command builder function."""
    def decorator(func):
        COMMANDS[name] = {
            'builder': func,
            'description': description,
        }
        return func
    return decorator


def list_commands():
    """Return available command names and descriptions."""
    return {name: info['description'] for name, info in COMMANDS.items()}


def build_command(name, **kwargs):
    """Build a BEAST command by name."""
    if name not in COMMANDS:
        available = ', '.join(COMMANDS.keys())
        raise ValueError(f"Unknown BEAST command '{name}'. Available: {available}")
    return COMMANDS[name]['builder'](**kwargs)


# ── Shared helpers ───────────────────────────────────────────────────

def _resolve_beast_home(beast_jar=None):
    """Resolve BEAST home directory from beast.jar path or PATH."""
    if beast_jar:
        jar = Path(beast_jar)
        if jar.parent.name == 'lib':
            return str(jar.parent.parent)
        return str(jar.parent)
    home = _discover_beast_home()
    if home:
        return home
    raise FileNotFoundError(
        "BEAST not found. Install BEAST and ensure 'beast' is on PATH, "
        "or set beast_jar in your config."
    )


def _java_cp_args(beast_jar=None):
    """Args for running a utility class from beast.jar (LogCombiner, TreeAnnotator)."""
    jar = beast_jar or _discover_beast_jar()
    if not jar:
        raise FileNotFoundError(
            "beast.jar not found. Install BEAST and ensure 'beast' is on PATH, "
            "or set beast_jar in your config."
        )
    return ['java', '-cp', str(jar)]


def _beast_base_args(beast_jar=None, beagle=None):
    """Args for running the main BEAST program.

    Uses the wrapper script ($BEAST_HOME/bin/beast) which sets up
    java.library.path for BEAGLE and plugin directories. Falls back
    to java -jar if the wrapper isn't found.
    """
    beast_home = _resolve_beast_home(beast_jar)
    wrapper = Path(beast_home) / 'bin' / 'beast'
    if wrapper.exists():
        args = [str(wrapper)]
    else:
        jar = beast_jar or _discover_beast_jar()
        if not jar:
            raise FileNotFoundError(
                "BEAST not found. Install BEAST and ensure 'beast' is on PATH, "
                "or set beast_jar in your config."
            )
        args = ['java', '-jar', str(jar)]

    if beagle:
        if getattr(beagle, 'threads', None):
            args.extend(['-beagle_threads', str(beagle.threads)])
        if getattr(beagle, 'gpu', None):
            args.append('-beagle_GPU')
        for arg in getattr(beagle, 'extra_args', []):
            args.append(str(arg))
    return args


# ── BEAST commands ───────────────────────────────────────────────────

@register('mcmc', 'Multi-chain MCMC run with native convergence monitoring')
def mcmc(beast_jar=None, xml_path=None, seed=None,
         chains=None, chain_threads=None, threads=None,
         convergence=True, convergence_every=None,
         chain_length=None, log_every=None,
         save_every=None, output_dir=None, prefix=None,
         overwrite=False, beagle=None, extra_args=None, **_kwargs):
    """Multi-chain BEAST run using native --chains flag."""
    args = _beast_base_args(beast_jar, beagle)

    if seed is not None:
        args.extend(['--seed', str(seed)])
    if chains is not None and chains > 1:
        args.extend(['--chains', str(chains)])
    if chain_threads is not None:
        args.extend(['--chain_threads', str(chain_threads)])
    if threads is not None:
        args.extend(['-nt', str(threads)])
    if convergence:
        args.append('--convergence')
    if convergence_every is not None:
        args.extend(['--convergence_every', str(convergence_every)])
    if chain_length is not None:
        args.extend(['-cl', str(chain_length)])
    if log_every is not None:
        args.extend(['-le', str(log_every)])
    if save_every is not None:
        args.extend(['--save_every', str(save_every)])
    if output_dir is not None:
        args.extend(['-out', str(output_dir)])
    if prefix is not None:
        args.extend(['-p', str(prefix)])
    if overwrite:
        args.append('-ow')
    if extra_args:
        args.extend(str(a) for a in extra_args)

    args.append(str(xml_path))
    return args


@register('resume', 'Resume BEAST from checkpoint')
def resume(beast_jar=None, xml_path=None,
           chains=None, chain_threads=None, threads=None,
           convergence=True, convergence_every=None,
           save_every=None, output_dir=None,
           beagle=None, extra_args=None, **_kwargs):
    """Resume a BEAST run from its last checkpoint."""
    args = _beast_base_args(beast_jar, beagle)

    args.extend(['--load_state', '--force_resume', '--append'])
    if chains is not None and chains > 1:
        args.extend(['--chains', str(chains)])
    if chain_threads is not None:
        args.extend(['--chain_threads', str(chain_threads)])
    if threads is not None:
        args.extend(['-nt', str(threads)])
    if convergence:
        args.append('--convergence')
    if convergence_every is not None:
        args.extend(['--convergence_every', str(convergence_every)])
    if save_every is not None:
        args.extend(['--save_every', str(save_every)])
    if output_dir is not None:
        args.extend(['-out', str(output_dir)])
    if extra_args:
        args.extend(str(a) for a in extra_args)

    args.append(str(xml_path))
    return args


# ── LogCombiner commands ─────────────────────────────────────────────

@register('logcombiner', 'Combine chain log files with burnin removal')
def logcombiner(beast_jar=None, input_files=None, output=None,
                prefix=None, burnin_percent=None, burnin_states=None,
                resample=None, renumber=True, trees=False, **_kwargs):
    """Combine chain logs using BEAST's LogCombiner.

    Can auto-discover chain files from a prefix (e.g., 'run' finds
    run.chain1.log, run.chain2.log, etc.) or take explicit input files.
    """
    args = _java_cp_args(beast_jar)
    args.append('dr.app.tools.logcombiner.LogCombiner')

    if trees:
        args.append('-t')
    if burnin_percent is not None:
        args.extend(['-bp', str(burnin_percent)])
    elif burnin_states is not None:
        args.extend(['-b', str(burnin_states)])
    if resample is not None:
        args.extend(['-r', str(resample)])
    if renumber:
        args.append('-n')

    if input_files:
        args.extend(str(f) for f in input_files)
    elif prefix:
        args.append(str(prefix))

    if output:
        args.append(str(output))

    return args


# ── TreeAnnotator commands ───────────────────────────────────────────

@register('treeannotator', 'Generate MCC tree with TreeAnnotator')
def treeannotator(beast_jar=None, input_trees=None, output=None,
                  target='hipstr', hpd=False, kde=False,
                  heights='median', burnin_trees=None, **_kwargs):
    """Run TreeAnnotator to produce a summary tree.

    Flags (BEAST 10.5.0 TreeAnnotator):
      --type|-t:    'hipstr' (default), 'mcc', 'mrhipstr'
      --heights|-nh: 'median', 'mean' (default), 'ca'
      --kde|-k:     construct KDE of node heights
      --hpdIntervals|-hi: HPD intervals
      --burninTrees|-bt: number of trees to discard
    """
    args = _java_cp_args(beast_jar)
    args.append('dr.app.tools.treeannotator.TreeAnnotator')

    args.extend(['--type', target])

    if heights:
        args.extend(['--heights', heights])

    if hpd:
        args.append('--hpdIntervals')
    if kde:
        args.append('--kde')

    if burnin_trees is not None:
        args.extend(['--burninTrees', str(burnin_trees)])

    if input_trees:
        args.append(str(input_trees))
    if output:
        args.append(str(output))

    return args


# ── LogAnalyser commands ─────────────────────────────────────────────

@register('loganalyser', 'Analyse log file with BEAST LogAnalyser (ESS, mean, HPD)')
def loganalyser(beast_jar=None, input_file=None, output=None,
                burnin=None, hpd=True, ess=True, short=False, **_kwargs):
    """Run BEAST's LogAnalyser for per-parameter ESS and summary statistics."""
    args = _java_cp_args(beast_jar)
    args.append('dr.app.tools.LogAnalyser')

    if burnin is not None:
        args.extend(['--burnin', str(burnin)])
    if hpd:
        args.append('--hpd')
    if ess:
        args.append('--ess')
    if short:
        args.append('--short')

    if input_file:
        args.append(str(input_file))
    if output:
        args.append(str(output))

    return args


# ── Future commands ──────────────────────────────────────────────────
# Add new BEAST invocation modes here. Example:
#
# @register('path_sampling', 'Path sampling for marginal likelihood estimation')
# def path_sampling(beast_jar=None, xml_path=None, steps=100,
#                   beagle=None, extra_args=None, **_kwargs):
#     args = _beast_base_args(beast_jar, beagle)
#     args.extend(['-path_sampling', str(steps)])
#     ...
