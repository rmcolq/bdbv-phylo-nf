#!/usr/bin/env python3
"""Pre-flight validation for BEAST XML files.

Catches common problems before launching a multi-day BEAST run.
Designed to give clear, actionable error messages for field teams.

Usage:
    python bin/validate_xml.py input.xml
    python bin/validate_xml.py --alignment alignment.fasta input.xml
"""

import argparse
import re
import sys
import xml.etree.ElementTree as ET
from pathlib import Path


def validate_xml(xml_path, alignment_path=None, verbose=True):
    """Validate a BEAST XML file. Returns (warnings, errors)."""
    warnings = []
    errors = []
    xml_path = Path(xml_path)

    if not xml_path.exists():
        errors.append(f"XML file not found: {xml_path}")
        return warnings, errors

    # Parse XML
    try:
        tree = ET.parse(xml_path)
        root = tree.getroot()
    except ET.ParseError as e:
        errors.append(f"XML is not valid — cannot parse: {e}")
        return warnings, errors

    # ── Taxa checks ──────────────────────────────────────────────
    taxa_block = root.find('.//taxa[@id="taxa"]')
    if taxa_block is None:
        errors.append("No <taxa id='taxa'> block found in XML")
        return warnings, errors

    taxon_ids = []
    for taxon in taxa_block.findall('taxon'):
        tid = taxon.get('id')
        if tid:
            taxon_ids.append(tid)

    if len(taxon_ids) == 0:
        errors.append("No taxa found in XML — the alignment may not have been inserted")
        return warnings, errors

    # Duplicate check
    seen = set()
    duplicates = []
    for tid in taxon_ids:
        if tid in seen:
            duplicates.append(tid)
        seen.add(tid)
    if duplicates:
        errors.append(
            f"Found {len(duplicates)} duplicate taxon ID(s). "
            f"First duplicate: {duplicates[0]}"
        )

    # Date check
    taxa_without_dates = []
    for taxon in taxa_block.findall('taxon'):
        tid = taxon.get('id')
        date_elem = taxon.find('date')
        if date_elem is None:
            taxa_without_dates.append(tid)
    if taxa_without_dates:
        errors.append(
            f"{len(taxa_without_dates)} taxon(s) have no date. "
            f"First: {taxa_without_dates[0]}. "
            f"Check that all sequence headers contain a parseable date."
        )

    # ── Alignment checks ─────────────────────────────────────────
    alignment_block = root.find('.//alignment[@id="alignment"]')
    if alignment_block is not None:
        sequences = alignment_block.findall('sequence')
        n_seqs = len(sequences)

        if n_seqs != len(taxon_ids):
            errors.append(
                f"Taxa count ({len(taxon_ids)}) does not match "
                f"sequence count ({n_seqs}). "
                f"The alignment and taxa blocks are out of sync."
            )

        # Check sequence lengths are consistent
        seq_lengths = set()
        for seq in sequences:
            text = ''.join(seq.itertext()).strip()
            taxon_ref = seq.find('taxon')
            if taxon_ref is not None:
                ref_id = taxon_ref.get('idref', '')
                text = text.replace(ref_id, '').strip()
            if text:
                seq_lengths.add(len(text))

        if len(seq_lengths) > 1:
            errors.append(
                f"Sequences have different lengths: {sorted(seq_lengths)}. "
                f"The alignment may be corrupted."
            )

    # Cross-check with alignment file if provided
    if alignment_path:
        alignment_path = Path(alignment_path)
        if alignment_path.exists():
            fasta_headers = set()
            with open(alignment_path) as f:
                for line in f:
                    if line.startswith('>'):
                        fasta_headers.add(line[1:].strip())

            xml_taxa = set(taxon_ids)
            missing_from_xml = fasta_headers - xml_taxa
            extra_in_xml = xml_taxa - fasta_headers

            if missing_from_xml:
                errors.append(
                    f"{len(missing_from_xml)} sequence(s) in alignment but not in XML. "
                    f"First: {next(iter(missing_from_xml))}"
                )
            if extra_in_xml:
                errors.append(
                    f"{len(extra_in_xml)} taxon(s) in XML but not in alignment. "
                    f"First: {next(iter(extra_in_xml))}"
                )

    # ── MCMC checks ──────────────────────────────────────────────
    mcmc_elem = root.find('.//mcmc[@id="mcmc"]')
    if mcmc_elem is not None:
        chain_length = mcmc_elem.get('chainLength')
        if chain_length:
            cl = int(chain_length)
            if cl < 1_000_000:
                warnings.append(
                    f"Chain length is {cl:,} — this is very short. "
                    f"Typical analyses need at least 100M states."
                )
    else:
        warnings.append("No <mcmc> element found — this may not be a valid BEAST XML")

    # ── SkyGrid checks ───────────────────────────────────────────
    skygrid = root.find('.//gmrfSkyGridLikelihood')
    if skygrid is not None:
        cutoff_param = root.find('.//parameter[@id="skygrid.cutOff"]')
        ngp_param = root.find('.//parameter[@id="skygrid.numGridPoints"]')

        if cutoff_param is not None:
            cutoff_val = cutoff_param.get('value')
            if cutoff_val:
                try:
                    cutoff = float(cutoff_val)
                    if cutoff <= 0:
                        errors.append(
                            f"SkyGrid cutOff is {cutoff} — must be positive. "
                            f"Check the anchor date."
                        )
                    elif cutoff > 100:
                        warnings.append(
                            f"SkyGrid cutOff is {cutoff:.1f} years — this spans "
                            f"a very long time period. Verify the anchor date."
                        )
                except ValueError:
                    errors.append(f"Cannot parse SkyGrid cutOff value: {cutoff_val}")

        if ngp_param is not None:
            ngp_val = ngp_param.get('value')
            if ngp_val:
                try:
                    ngp = float(ngp_val)
                    if ngp < 1:
                        errors.append(
                            f"SkyGrid numGridPoints is {ngp} — must be at least 1."
                        )
                except ValueError:
                    errors.append(f"Cannot parse SkyGrid numGridPoints: {ngp_val}")

        # Check logPopSize dimension matches numGridPoints
        pop_param = root.find('.//parameter[@id="skygrid.logPopSize"]')
        if pop_param is not None and ngp_param is not None:
            dim = pop_param.get('dimension')
            ngp_val = ngp_param.get('value')
            if dim and ngp_val:
                try:
                    expected_dim = int(float(ngp_val)) + 1
                    actual_dim = int(dim)
                    if actual_dim != expected_dim:
                        errors.append(
                            f"SkyGrid logPopSize dimension ({actual_dim}) should be "
                            f"numGridPoints + 1 ({expected_dim}). "
                            f"The XML generation may have a bug."
                        )
                except ValueError:
                    pass

    # ── Operator weight check ────────────────────────────────────
    n_taxa = len(taxon_ids)
    subtree_leap = root.find('.//subtreeLeap')
    if subtree_leap is not None:
        weight = subtree_leap.get('weight')
        if weight:
            try:
                w = float(weight)
                if n_taxa > 10 and abs(w - n_taxa) > n_taxa * 0.5:
                    warnings.append(
                        f"subtreeLeap weight ({w}) differs significantly from "
                        f"taxa count ({n_taxa}). "
                        f"Operator weights should scale with the number of taxa."
                    )
            except ValueError:
                pass

    # ── Logging checks ───────────────────────────────────────────
    file_log = root.find('.//log[@id="fileLog"]')
    if file_log is not None:
        log_every = file_log.get('logEvery')
        filename = file_log.get('fileName')
        if log_every and chain_length:
            try:
                n_samples = int(chain_length) / int(log_every)
                if n_samples > 100_000:
                    warnings.append(
                        f"Log will have {n_samples:,.0f} samples — this is very large "
                        f"and may slow down postprocessing. "
                        f"Consider increasing log_every."
                    )
                elif n_samples < 100:
                    warnings.append(
                        f"Log will have only {n_samples:,.0f} samples — "
                        f"this may not be enough for reliable ESS estimates."
                    )
            except (ValueError, ZeroDivisionError):
                pass

    # ── Report ───────────────────────────────────────────────────
    if verbose:
        print(f"\nPre-flight check: {xml_path.name}")
        print(f"  Taxa: {len(taxon_ids)}")
        if mcmc_elem is not None and chain_length:
            print(f"  Chain length: {int(chain_length):,}")
        if skygrid is not None:
            print(f"  Model: SkyGrid")
            if cutoff_param is not None:
                print(f"  SkyGrid cutOff: {cutoff_param.get('value')}")
            if ngp_param is not None:
                print(f"  SkyGrid gridPoints: {ngp_param.get('value')}")

        if not errors and not warnings:
            print(f"  Status: PASSED — ready to run")
        elif errors:
            print(f"\n  ERRORS (must fix before running):")
            for e in errors:
                print(f"    ✗ {e}")
        if warnings:
            print(f"\n  WARNINGS (review before running):")
            for w in warnings:
                print(f"    ! {w}")
        print()

    return warnings, errors


def main():
    parser = argparse.ArgumentParser(
        description='Pre-flight validation for BEAST XML files.',
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument('xml', help='BEAST XML file to validate')
    parser.add_argument('--alignment', '-a', default=None,
                        help='Cross-check against this FASTA alignment')
    args = parser.parse_args()

    warnings, errors = validate_xml(args.xml, args.alignment)
    if errors:
        sys.exit(1)


if __name__ == '__main__':
    main()
