#!/usr/bin/env python3
"""Generate BEAST XML from a template by swapping in taxa, alignment, and parameters.

Supports any base template (constant, exponential, logistic, skygrid) with an
optional MAT (mutation-annotated tree) flag that transforms the likelihood and
operators. MAT can be applied to any population model.

Usage:
    # From config (recommended):
    python bin/generate_beast_xml.py --config my_config.yaml

    # Direct:
    python bin/generate_beast_xml.py \
        -a alignment.fasta \
        -o output/ \
        -p BDBV2026 \
        --model skygrid \
        --mat \
        --anchor-date 2025-11-08
"""

import argparse
import json
import re
import sys
from datetime import datetime
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))


def parse_date(s):
    for fmt in ('%Y-%m-%d', '%Y-%m', '%Y'):
        try:
            return datetime.strptime(s, fmt).date()
        except ValueError:
            continue
    return None


def date_to_fracyear(d):
    year = d.year
    jan1 = datetime(year, 1, 1).date()
    days_in_year = 366 if (year % 4 == 0 and (year % 100 != 0 or year % 400 == 0)) else 365
    return year + (d - jan1).days / days_in_year


def header_to_date_str(header):
    parts = header.split('|')
    return parts[5] if len(parts) >= 6 else parts[-1]


def header_to_fracyear(header):
    d = parse_date(header_to_date_str(header))
    return date_to_fracyear(d) if d else None


def parse_alignment(fasta_path):
    seqs = {}
    order = []
    current = None
    chunks = []
    with open(fasta_path) as f:
        for line in f:
            line = line.rstrip()
            if line.startswith('>'):
                if current is not None:
                    seqs[current] = ''.join(chunks)
                current = line[1:]
                order.append(current)
                chunks = []
            else:
                chunks.append(line)
    if current is not None:
        seqs[current] = ''.join(chunks)
    return seqs, order


def compute_skygrid_params(headers, anchor_date, grid_interval_days=7):
    """Compute SkyGrid cutOff and numGridPoints from sample dates."""
    anchor = parse_date(anchor_date)
    if anchor is None:
        print(f"ERROR: could not parse anchor date '{anchor_date}'", file=sys.stderr)
        sys.exit(1)

    latest = None
    for h in headers:
        d = parse_date(header_to_date_str(h))
        if d and (latest is None or d > latest):
            latest = d

    interval_years = grid_interval_days / 365.25
    n_intervals = round((latest - anchor).days / grid_interval_days)
    if n_intervals < 1:
        print(f"ERROR: anchor date {anchor_date} is after the latest sample {latest}",
              file=sys.stderr)
        sys.exit(1)
    cutoff = n_intervals * interval_years
    num_grid_points = n_intervals - 1

    print(f"  SkyGrid: anchor={anchor_date}, latest={latest}, "
          f"interval={grid_interval_days}d, "
          f"numGridPoints={num_grid_points}, cutOff={cutoff:.10f}")

    return {'numGridPoints': num_grid_points, 'cutOff': cutoff}


def apply_mat_transform(text, n_taxa):
    """Transform a standard BEAST XML to use mutation-annotated tree (MAT) likelihood.

    This replaces:
    - treeDataLikelihood → matDataLikelihood
    - Adds mutationHistoryResampler and matStatistic elements
    - Adds mutationHistoryGibbsOperator to operators
    - Adds matStatistic to file log
    - Adds unique="false" to patterns
    - Adds .mat suffix to output filenames
    """
    # 1. Add unique="false" to patterns element
    text = re.sub(
        r'(<patterns\s+id="patterns"[^>]*?)(\s*>)',
        lambda m: m.group(1) + ' unique="false">' if 'unique=' not in m.group(0)
        else m.group(0),
        text)

    # 2. Replace treeDataLikelihood with matDataLikelihood
    # Extract the branch rates model ref from the existing likelihood
    text = re.sub(
        r'<treeDataLikelihood\s+id="treeLikelihood"[^>]*>.*?</treeDataLikelihood>',
        '\t<!-- Mutation-annotated tree (MAT) likelihood for tree given sequence data   -->\n'
        '\t<matDataLikelihood id="treeLikelihood">\n'
        '\t\t<patterns idref="patterns"/>\n'
        '\t\t<treeModel idref="treeModel"/>\n'
        '\t\t<gtrModel idref="gtr"/>\n'
        '\t\t<siteModel idref="siteModel"/>\n'
        '\t\t<strictClockBranchRates idref="branchRates"/>\n'
        '\t</matDataLikelihood>\n\n'
        '\t<!-- Resamples the ancestral states and hits along with SPR moves            -->\n'
        '\t<mutationHistoryResampler id="matResampler" siteSelection="all">\n'
        '\t\t<matDataLikelihood idref="treeLikelihood"/>\n'
        '\t</mutationHistoryResampler>\n\n'
        '\t<!-- Number of mutations (hits) and ambiguities in the MAT                   -->\n'
        '\t<matStatistic id="mat" name="mat">\n'
        '\t\t<matDataLikelihood idref="treeLikelihood"/>\n'
        '\t</matStatistic>',
        text,
        flags=re.DOTALL)

    # 3. Add mutationHistoryGibbsOperator after fixedHeightSubtreePruneRegraft
    gibbs_weight = round(n_taxa / 10, 1)
    gibbs_op = (
        f'\t\t<mutationHistoryGibbsOperator weight="{gibbs_weight}" size="3">\n'
        f'\t\t\t<mutationHistoryResampler idref="matResampler"/>\n'
        f'\t\t</mutationHistoryGibbsOperator>'
    )
    text = re.sub(
        r'(</fixedHeightSubtreePruneRegraft>)',
        r'\1\n' + gibbs_op,
        text)

    # 4. Add matStatistic to file log (before strictClockBranchRates line)
    text = re.sub(
        r'(\t\t<strictClockBranchRates idref="branchRates"/>\n'
        r'([ \t]*<(?:gmrfSkyGridLikelihood|coalescentLikelihood)))',
        '\t\t<matStatistic idref="mat"/>\n\t\t<strictClockBranchRates idref="branchRates"/>\n\\2',
        text)

    # Also handle case where strictClockBranchRates is the last logged item before </log>
    if '<matStatistic idref="mat"/>' not in text.split('</log>')[0].split('<log id="fileLog"')[-1]:
        text = re.sub(
            r'(<treeDataLikelihood idref="treeLikelihood"/>[\s\n]*)'
            r'(<strictClockBranchRates idref="branchRates"/>)',
            r'\1<matStatistic idref="mat"/>\n\t\t\2',
            text)

    # 5. Add .mat suffix to output filenames (log, trees, ops, chkpt)
    text = re.sub(r'(fileName="[^"]+)(\.log")', r'\1.mat\2', text)
    text = re.sub(r'(fileName="[^"]+)(\.trees")', r'\1.mat\2', text)
    text = re.sub(r'(fileName="[^"]+)(\.chkpt")', r'\1.mat\2', text)
    text = re.sub(r'(operatorAnalysis="[^"]+)(\.ops")', r'\1.mat\2', text)

    return text


def generate_xml(template_path, headers, seqs, skygrid_params,
                 new_prefix, chain_length, log_every, output_path,
                 mat=False, grid_interval_days=7):
    """Generate a BEAST XML from a template by swapping taxa, alignment, and params."""
    text = open(template_path).read()
    n = len(headers)

    # Replace output prefix: find existing prefix from fileLog fileName
    m = re.search(r'<log\s+id="fileLog"[^>]*fileName="([^"]+)\.log"', text)
    if not m:
        print(f'  WARNING: could not find fileLog in {template_path}, skipping')
        return
    old_prefix = m.group(1)
    text = text.replace(old_prefix, new_prefix)

    # Replace taxa block
    taxa_lines = ['\t<taxa id="taxa">']
    for h in headers:
        fy = header_to_fracyear(h)
        if fy is None:
            continue
        taxa_lines.append(f'\t\t<taxon id="{h}">')
        taxa_lines.append(f'\t\t\t<date value="{fy}" direction="forwards" units="years"/>')
        taxa_lines.append(f'\t\t</taxon>')
    taxa_lines.append('\t</taxa>')
    taxa_block = '\n'.join(taxa_lines)
    text = re.sub(r'\t<taxa id="taxa">.*?</taxa>', taxa_block, text, flags=re.DOTALL)

    # Replace alignment block
    aln_lines = ['\t<alignment id="alignment" dataType="nucleotide">']
    for h in headers:
        aln_lines.append(f'\t\t<sequence>')
        aln_lines.append(f'\t\t\t<taxon idref="{h}"/>')
        aln_lines.append(f'\t\t\t{seqs[h]}')
        aln_lines.append(f'\t\t</sequence>')
    aln_lines.append('\t</alignment>')
    aln_block = '\n'.join(aln_lines)
    text = re.sub(r'\t<alignment id="alignment"[^>]*>.*?</alignment>', aln_block, text, flags=re.DOTALL)

    # Update taxa count comments
    text = re.sub(r'<!-- ntax=\d+', f'<!-- ntax={n}', text)

    # Update SkyGrid parameters if present
    if skygrid_params and 'skygrid.numGridPoints' in text:
        ngp = skygrid_params['numGridPoints']
        cutoff = skygrid_params['cutOff']
        text = re.sub(
            r'(<parameter\s+id="skygrid\.logPopSize"\s+dimension=")\d+(")',
            rf'\g<1>{ngp + 1}\2', text)
        text = re.sub(
            r'(<parameter\s+id="skygrid\.numGridPoints"\s+value=")[^"]+(")',
            rf'\g<1>{ngp}.0\2', text)
        text = re.sub(
            r'(<parameter\s+id="skygrid\.cutOff"\s+value=")[^"]+(")',
            rf'\g<1>{cutoff:.10f}\2', text)

    # Scale operator weights by taxa count
    text = re.sub(
        r'(<subtreeLeap\s+size="[^"]*"\s+weight=")\S+(")',
        rf'\g<1>{n}\2', text)
    text = re.sub(
        r'(<fixedHeightSubtreePruneRegraft\s+weight=")\S+(")',
        rf'\g<1>{round(n / 10, 1)}\2', text)

    # Update chain length and logging intervals
    text = re.sub(
        r'(<mcmc\s+id="mcmc"\s+chainLength=")\d+(")',
        rf'\g<1>{chain_length}\2', text)
    text = re.sub(
        r'(<log\s+id="fileLog"\s+logEvery=")\d+(")',
        rf'\g<1>{log_every}\2', text)
    text = re.sub(
        r'(<logTree\s+id="treeFileLog"\s+logEvery=")\d+(")',
        rf'\g<1>{log_every}\2', text)

    # Update checkpoint intervals
    burnin = chain_length // 10
    text = re.sub(r'(burnin=")\d+(")', rf'\g<1>{burnin}\2', text)
    text = re.sub(
        r'(checkpointEvery=")\d+(")',
        rf'\g<1>{chain_length // 10}\2', text)
    text = re.sub(
        r'(checkpointFinal=")\d+(")',
        rf'\g<1>{chain_length}\2', text)

    # Apply MAT transformation if requested
    if mat:
        text = apply_mat_transform(text, n)

    with open(output_path, 'w') as f:
        f.write(text)

    # Write metadata (youngest sample date, model info) for downstream tools
    fracyears = [header_to_fracyear(h) for h in headers]
    fracyears = [fy for fy in fracyears if fy is not None]
    metadata = {
        'n_taxa': n,
        'mat': mat,
        'youngest_tip': max(fracyears) if fracyears else None,
        'oldest_tip': min(fracyears) if fracyears else None,
    }
    if skygrid_params:
        metadata['skygrid'] = skygrid_params
    meta_path = output_path.with_suffix('.meta.json')
    with open(meta_path, 'w') as f:
        json.dump(metadata, f, indent=2)

    mat_label = ' + MAT' if mat else ''
    print(f'  Wrote {output_path} ({n} taxa{mat_label})')


def main():
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('-a', '--alignment', required=True,
                        help='Input FASTA alignment')
    parser.add_argument('-o', '--outdir', required=True, type=Path,
                        help='Output directory for generated XMLs')
    parser.add_argument('-p', '--prefix', required=True,
                        help='Prefix for output file names and BEAST log files')
    parser.add_argument('--model', default='skygrid',
                        choices=['constant', 'exponential', 'logistic', 'skygrid'],
                        help='Population size model (default: skygrid)')
    parser.add_argument('--template', default=None,
                        help='Explicit template path (overrides --model)')
    parser.add_argument('--mat', action='store_true', default=False,
                        help='Enable mutation-annotated tree (MAT) likelihood')
    parser.add_argument('--no-mat', dest='mat', action='store_false',
                        help='Disable MAT (use standard treeDataLikelihood)')
    parser.add_argument('--anchor-date', default=None,
                        help='SkyGrid anchor date (YYYY-MM-DD). Required for skygrid model.')
    parser.add_argument('--grid-interval-days', type=int, default=7,
                        help='SkyGrid grid interval in days (default: 7)')
    parser.add_argument('--chain-length', type=int, default=500_000_000,
                        help='MCMC chain length (default: 500M)')
    parser.add_argument('--log-every', type=int, default=50_000,
                        help='Log sampling interval (default: 50000)')

    # Legacy per-template flags (still supported for backwards compatibility)
    parser.add_argument('--template-egc', default=None, help=argparse.SUPPRESS)
    parser.add_argument('--template-sg', default=None, help=argparse.SUPPRESS)
    parser.add_argument('--template-lgc', default=None, help=argparse.SUPPRESS)
    parser.add_argument('--template-mat', default=None, help=argparse.SUPPRESS)

    args = parser.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)

    print(f"Reading alignment: {args.alignment}")
    seqs, headers = parse_alignment(args.alignment)
    print(f"  {len(headers)} sequences, {len(seqs[headers[0]])} sites")

    # Legacy mode: if old per-template flags are used, honor them
    if any([args.template_egc, args.template_sg, args.template_lgc, args.template_mat]):
        _run_legacy(args, seqs, headers)
        return

    # Resolve template
    if args.template:
        template_path = args.template
    else:
        from config import resolve_template
        template_path = resolve_template(args.model)

    if not Path(template_path).exists():
        print(f"ERROR: Template not found: {template_path}", file=sys.stderr)
        sys.exit(1)

    # Compute SkyGrid params if needed
    skygrid_params = None
    is_skygrid = args.model == 'skygrid' or 'SG' in str(template_path)
    if is_skygrid:
        if not args.anchor_date:
            print("ERROR: --anchor-date is required for SkyGrid model", file=sys.stderr)
            sys.exit(1)
        skygrid_params = compute_skygrid_params(
            headers, args.anchor_date, args.grid_interval_days)

    # Build output filename
    model_tag = {
        'constant': 'GTR_CS',
        'exponential': 'GTR_EGC',
        'logistic': 'GTR_LGC',
        'skygrid': 'GTR_SG',
    }.get(args.model, 'GTR_SG')
    mat_tag = '.mat' if args.mat else ''
    out_path = args.outdir / f"{args.prefix}.{model_tag}{mat_tag}.xml"

    print(f"\nGenerating XML: model={args.model}, mat={args.mat}")
    generate_xml(
        Path(template_path), headers, seqs, skygrid_params,
        args.prefix, args.chain_length, args.log_every, out_path,
        mat=args.mat, grid_interval_days=args.grid_interval_days,
    )

    print("\nDone.")


def _run_legacy(args, seqs, headers):
    """Handle legacy per-template flag invocations."""
    if args.template_egc:
        print(f"\nGenerating EGC XML from {args.template_egc}")
        out_path = args.outdir / f"{args.prefix}.GTR_EGC.xml"
        generate_xml(Path(args.template_egc), headers, seqs,
                     None, args.prefix, args.chain_length, args.log_every, out_path)

    if args.template_sg:
        print(f"\nGenerating SkyGrid XML from {args.template_sg}")
        sg_params = compute_skygrid_params(headers, args.anchor_date)
        out_path = args.outdir / f"{args.prefix}.GTR_SG.xml"
        generate_xml(Path(args.template_sg), headers, seqs,
                     sg_params, args.prefix, args.chain_length, args.log_every, out_path)

    if args.template_lgc:
        print(f"\nGenerating LGC XML from {args.template_lgc}")
        out_path = args.outdir / f"{args.prefix}.GTR_LGC.xml"
        generate_xml(Path(args.template_lgc), headers, seqs,
                     None, args.prefix, args.chain_length, args.log_every, out_path)

    if args.template_mat:
        print(f"\nGenerating MAT SkyGrid XML from {args.template_mat}")
        sg_params = compute_skygrid_params(headers, args.anchor_date)
        out_path = args.outdir / f"{args.prefix}.GTR_SG.mat.xml"
        generate_xml(Path(args.template_mat), headers, seqs,
                     sg_params, args.prefix, args.chain_length, args.log_every, out_path)

    print("\nDone.")


if __name__ == '__main__':
    main()
