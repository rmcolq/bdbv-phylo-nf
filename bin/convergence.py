#!/usr/bin/env python3
"""Convergence monitoring for BEAST runs.

Parses BEAST log files and --convergence output to assess whether chains
have converged. Provides plain-language summaries for field teams.

Two modes:
  1. Checkpoint check: "Are we converged enough to stop?"
  2. Progress report: "How are we doing so far?"
"""

import json
import math
import sys
from datetime import datetime
from pathlib import Path


# ── ESS computation ──────────────────────────────────────────────────

def compute_ess(values):
    """Compute effective sample size using autocorrelation."""
    n = len(values)
    if n < 10:
        return float(n)

    mean = sum(values) / n
    centered = [v - mean for v in values]

    var = sum(c * c for c in centered) / n
    if var == 0:
        return float(n)

    max_lag = min(n - 1, 2000)
    act = 0.0
    for lag in range(1, max_lag + 1):
        autocorr = sum(centered[i] * centered[i + lag] for i in range(n - lag)) / (n * var)
        if autocorr < 0.05:
            break
        act += autocorr

    act = 1.0 + 2.0 * act
    if act < 1.0:
        act = 1.0

    return n / act


# ── Log file parsing ─────────────────────────────────────────────────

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


KEY_PARAMS = {'posterior', 'likelihood', 'prior', 'treelength', 'clock.rate',
              'growthrate', 'doublingtime', 'logistic.t50'}
KEY_PREFIXES = ('treemodel.rootheight', 'rootheight',
                'skygrid.', 'skyline.', 'skygrid.precision')


def is_key_param(name):
    low = name.lower()
    if low in KEY_PARAMS:
        return True
    return any(low.startswith(p) for p in KEY_PREFIXES)


# ── Convergence assessment ───────────────────────────────────────────

def assess_log(log_path, burnin_fraction=0.1, min_ess=200):
    """Assess convergence of a single BEAST log file.

    Returns a dict with:
        params: list of {name, ess, is_key, converged}
        summary: plain-language summary string
        converged: bool — all key params above min_ess
        n_samples: total samples after burnin
        n_key_converged: count of converged key params
        n_key_total: count of key params
    """
    headers, rows = parse_log(log_path)
    if not headers or not rows:
        return {
            'params': [],
            'summary': f"No data found in {log_path}",
            'converged': False,
            'n_samples': 0,
            'n_key_converged': 0,
            'n_key_total': 0,
        }

    n_burnin = int(len(rows) * burnin_fraction)
    kept = rows[n_burnin:]

    if not kept:
        return {
            'params': [],
            'summary': f"No samples left after removing {burnin_fraction:.0%} burnin",
            'converged': False,
            'n_samples': 0,
            'n_key_converged': 0,
            'n_key_total': 0,
        }

    params = []
    n_key = 0
    n_key_converged = 0

    for i, name in enumerate(headers):
        if name.lower() == 'state':
            continue
        values = [row[i] for row in kept]
        ess = compute_ess(values)
        key = is_key_param(name)
        converged = ess >= min_ess

        if key:
            n_key += 1
            if converged:
                n_key_converged += 1

        params.append({
            'name': name,
            'ess': ess,
            'is_key': key,
            'converged': converged,
        })

    all_converged = n_key_converged == n_key
    summary = _build_summary(n_key_converged, n_key, min_ess, len(kept), all_converged)

    return {
        'params': params,
        'summary': summary,
        'converged': all_converged,
        'n_samples': len(kept),
        'n_key_converged': n_key_converged,
        'n_key_total': n_key,
    }


def assess_combined_logs(log_paths, burnin_fraction=0.1, min_ess=200):
    """Assess convergence across multiple chain logs (combined).

    Combines all chains after burnin removal, then computes ESS on the
    combined trace. This is the standard approach for multi-chain assessment.
    """
    all_headers = None
    all_rows = []

    for log_path in log_paths:
        headers, rows = parse_log(log_path)
        if not headers or not rows:
            continue

        if all_headers is None:
            all_headers = headers
        elif headers != all_headers:
            print(f"  Warning: headers differ in {log_path}, skipping", file=sys.stderr)
            continue

        n_burnin = int(len(rows) * burnin_fraction)
        kept = rows[n_burnin:]
        all_rows.extend(kept)

    if not all_rows or all_headers is None:
        return {
            'params': [],
            'summary': "No data found across chain logs",
            'converged': False,
            'n_samples': 0,
            'n_chains': len(log_paths),
            'n_key_converged': 0,
            'n_key_total': 0,
        }

    params = []
    n_key = 0
    n_key_converged = 0

    for i, name in enumerate(all_headers):
        if name.lower() == 'state':
            continue
        values = [row[i] for row in all_rows]
        ess = compute_ess(values)
        key = is_key_param(name)
        converged = ess >= min_ess

        if key:
            n_key += 1
            if converged:
                n_key_converged += 1

        params.append({
            'name': name,
            'ess': ess,
            'is_key': key,
            'converged': converged,
        })

    all_converged = n_key_converged == n_key
    summary = _build_summary(n_key_converged, n_key, min_ess, len(all_rows), all_converged)

    return {
        'params': params,
        'summary': summary,
        'converged': all_converged,
        'n_samples': len(all_rows),
        'n_chains': len(log_paths),
        'n_key_converged': n_key_converged,
        'n_key_total': n_key,
    }


# ── Plain-language output ────────────────────────────────────────────

def _build_summary(n_converged, n_total, min_ess, n_samples, all_converged):
    if n_total == 0:
        return "No key parameters found to check."
    pct = (n_converged / n_total) * 100
    if all_converged:
        return (
            f"Converged: all {n_total} key parameters have ESS >= {min_ess} "
            f"({n_samples:,} samples)."
        )
    else:
        n_remaining = n_total - n_converged
        return (
            f"{n_converged} of {n_total} key parameters converged ({pct:.0f}%). "
            f"{n_remaining} parameter(s) still need more sampling."
        )


def print_progress_report(result, checkpoint_num=None, max_checkpoints=None, chain_id=None):
    """Print a human-readable progress report to stdout."""
    header_parts = []
    if chain_id is not None:
        header_parts.append(f"Chain {chain_id}")
    if checkpoint_num is not None:
        if max_checkpoints:
            header_parts.append(f"Checkpoint {checkpoint_num} of ~{max_checkpoints}")
        else:
            header_parts.append(f"Checkpoint {checkpoint_num}")

    if header_parts:
        print(f"  {' | '.join(header_parts)}")

    print(f"    {result['summary']}")

    # Show the worst-performing key params if not converged
    if not result['converged']:
        low_ess = [p for p in result['params'] if p['is_key'] and not p['converged']]
        low_ess.sort(key=lambda p: p['ess'])
        shown = low_ess[:5]
        if shown:
            print(f"    Lowest ESS values:")
            for p in shown:
                print(f"      {p['name']}: {p['ess']:.0f} (need {200})")
            if len(low_ess) > 5:
                print(f"      ... and {len(low_ess) - 5} more")


def print_checkpoint_decision(converged, checkpoint_num, max_checkpoints):
    """Print the decision after a checkpoint check."""
    if converged:
        print(f"\n  Run complete — all key parameters have converged.")
        print(f"  Moving to postprocessing.\n")
    elif checkpoint_num >= max_checkpoints:
        print(f"\n  Reached maximum checkpoints ({max_checkpoints}).")
        print(f"  Not all parameters have converged, but continuing to postprocessing.")
        print(f"  You may want to run additional chains and re-process.\n")
    else:
        print(f"\n  Not yet converged — continuing to next checkpoint.\n")


# ── Chain registry ───────────────────────────────────────────────────

def load_chain_registry(path):
    """Load chain registry from JSON, or return empty structure."""
    path = Path(path)
    if path.exists():
        with open(path) as f:
            return json.load(f)
    return {'chains': [], 'created': datetime.now().isoformat()}


def save_chain_registry(registry, path):
    """Save chain registry to JSON."""
    registry['updated'] = datetime.now().isoformat()
    with open(path, 'w') as f:
        json.dump(registry, f, indent=2)


def update_chain_status(registry, chain_id, status, convergence_result=None,
                        current_state=None, checkpoint_num=None):
    """Update a chain's status in the registry."""
    for chain in registry['chains']:
        if chain['id'] == chain_id:
            chain['status'] = status
            if current_state is not None:
                chain['current_state'] = current_state
            if checkpoint_num is not None:
                chain['checkpoints_completed'] = checkpoint_num
            if convergence_result is not None:
                chain['convergence'] = {
                    'n_key_converged': convergence_result['n_key_converged'],
                    'n_key_total': convergence_result['n_key_total'],
                    'converged': convergence_result['converged'],
                    'timestamp': datetime.now().isoformat(),
                }
            chain['updated'] = datetime.now().isoformat()
            return

    registry['chains'].append({
        'id': chain_id,
        'status': status,
        'current_state': current_state,
        'checkpoints_completed': checkpoint_num,
        'created': datetime.now().isoformat(),
        'updated': datetime.now().isoformat(),
    })
