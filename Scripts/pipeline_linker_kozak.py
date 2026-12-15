# -*- coding: utf-8 -*-
"""
Mitochondrial Linker Extraction and In-Frame Kozak Motif Screening Pipeline.

Extracts amino acid and corresponding coding DNA (CDS) linker regions located
between the predicted mitochondrial targeting peptide (mTP) cleavage site
(TargetP 2.0) and the first N-terminal conserved domain (NCBI Batch CD-Search),
then screens for complete linker DNA sequences harboring an in-frame Kozak
consensus motif: 5'-C[AG]CCATGG-3' (5'-CRCCATGG-3').

Usage example:
    python pipeline_linker_kozak.py \
        --protein data/proteins.fasta \
        --cds data/cds.fasta \
        --cdd data/hitdata.txt \
        --targetp data/targetp_summary.txt \
        --out results \
        --prefix sample
"""

import argparse
import os
import re

from Bio import SeqIO


def parse_args():
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(
        description=(
            "Extract mTP-to-domain linker regions (protein & CDS) and screen "
            "for in-frame Kozak motifs (5'-CRCCATGG-3')."
        )
    )
    parser.add_argument(
        "-p", "--protein",
        default="proteins.fasta",
        help="Input raw protein FASTA file (default: proteins.fasta).",
    )
    parser.add_argument(
        "-c", "--cds",
        default="cds.fasta",
        help="Input full-length coding DNA (CDS) FASTA file; pass '' to skip DNA steps (default: cds.fasta).",
    )
    parser.add_argument(
        "--cdd",
        default="hitdata.txt",
        help="Input NCBI Batch CD-Search hitdata file (default: hitdata.txt).",
    )
    parser.add_argument(
        "--targetp",
        default="targetp_summary.txt",
        help="Input TargetP 2.0 summary file (default: targetp_summary.txt).",
    )
    parser.add_argument(
        "-o", "--out",
        default="linker_kozak_results",
        help="Output directory (default: ./linker_kozak_results).",
    )
    parser.add_argument(
        "--prefix",
        default="sample",
        help="Prefix for output filenames (default: sample).",
    )
    parser.add_argument(
        "--require-mtp",
        action="store_true",
        help="If set, retain only proteins with a TargetP-predicted mTP cleavage site (> 0).",
    )
    return parser.parse_args()


def clean_fasta_headers(input_fasta, output_fasta):
    """Step 1: Simplify FASTA headers by keeping only the first whitespace-delimited ID."""
    records = []
    for record in SeqIO.parse(input_fasta, "fasta"):
        record.id = record.id.split()[0]
        record.description = ""
        records.append(record)
    SeqIO.write(records, output_fasta, "fasta")
    print(f"[Step 1/6] Cleaned {len(records)} protein FASTA headers -> {output_fasta}")


def parse_cdd_results(hitdata_file):
    """Step 2: Parse NCBI CDD hitdata and record the most N-terminal domain start (1-based)."""
    domain_starts = {}
    with open(hitdata_file, "r", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.strip().split("\t")
            if len(parts) < 4:
                continue

            query_raw = parts[0]
            if ">" in query_raw:
                prot_id = query_raw.split(">")[1].split()[0]
            else:
                prot_id = query_raw.split()[0]
            prot_id = prot_id.strip(".,;:|")

            try:
                from_pos = int(parts[3])
            except ValueError:
                continue

            if prot_id not in domain_starts or from_pos < domain_starts[prot_id]:
                domain_starts[prot_id] = from_pos

    print(f"[Step 2/6] Parsed N-terminal conserved domain starts for {len(domain_starts)} proteins.")
    return domain_starts


def parse_targetp_results(targetp_file):
    """Step 3: Parse TargetP 2.0 summary and extract mTP cleavage site end positions (1-based)."""
    mtp_ends = {}
    with open(targetp_file, "r", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.strip().split()
            if len(parts) < 2:
                continue

            prot_id = parts[0].strip(".,;:|")
            prediction = parts[1]

            if prediction == "mTP":
                # Search from column 3 onward to avoid matching hyphens in protein IDs
                for token in parts[2:]:
                    if "-" in token and token.split("-")[0].isdigit():
                        mtp_ends[prot_id] = int(token.split("-")[0])
                        break
                if prot_id not in mtp_ends:
                    mtp_ends[prot_id] = 0

    print(f"[Step 3/6] Parsed mTP cleavage positions for {len(mtp_ends)} proteins.")
    return mtp_ends


def extract_regions(
    fasta_file,
    cds_file,
    domain_starts_dict,
    mtp_ends_dict,
    out_aa_fasta,
    out_dna_fasta,
    require_mtp=False,
):
    """
    Step 4 & 5: Extract protein linker regions (from mTP end + 1 to domain start, inclusive)
    and their corresponding in-frame CDS nucleotide sequences.
    """
    prot_dict = {record.id: record for record in SeqIO.parse(fasta_file, "fasta")}
    cds_dict = (
        {record.id: record for record in SeqIO.parse(cds_file, "fasta")}
        if cds_file
        else {}
    )

    aa_records = []
    dna_records = []
    mismatch_warn = 0

    for prot_id, domain_start in domain_starts_dict.items():
        if prot_id not in prot_dict:
            continue
        if require_mtp and mtp_ends_dict.get(prot_id, 0) <= 0:
            continue

        record = prot_dict[prot_id]
        start_idx = mtp_ends_dict.get(prot_id, 0)  # 0-based start (residue mTP_end + 1)
        end_idx = domain_start                     # 0-based exclusive end (includes domain_start)

        # Extract amino acid linker
        if start_idx < end_idx <= len(record.seq):
            sub_record = record[start_idx:end_idx]
            sub_record.id = f"{prot_id}_linker"
            sub_record.description = f"mTP_end({start_idx}) to domain_start({domain_start})"
            aa_records.append(sub_record)

            # Extract corresponding CDS nucleotide linker
            if prot_id in cds_dict:
                cds_record = cds_dict[prot_id]
                dna_start = start_idx * 3
                dna_end = end_idx * 3
                if dna_start < dna_end <= len(cds_record.seq):
                    dna_sub = cds_record[dna_start:dna_end]
                    dna_sub.id = f"{prot_id}_linker_dna"
                    dna_sub.description = (
                        f"Nucleotide region corresponding to aa {start_idx + 1} to {end_idx}"
                    )
                    # Sanity check: verify translated CDS matches extracted protein linker
                    if str(dna_sub.seq.translate()) != str(sub_record.seq):
                        mismatch_warn += 1
                    dna_records.append(dna_sub)

    SeqIO.write(aa_records, out_aa_fasta, "fasta")
    print(f"[Step 4/6] Extracted {len(aa_records)} amino acid linkers -> {out_aa_fasta}")

    if cds_file:
        SeqIO.write(dna_records, out_dna_fasta, "fasta")
        print(f"[Step 5/6] Extracted {len(dna_records)} nucleotide linkers -> {out_dna_fasta}")
        if mismatch_warn > 0:
            print(
                f"[Warning] {mismatch_warn} nucleotide linker(s) did not translate identically "
                "to the corresponding protein linker. Check for 5' UTRs or ID/version mismatches."
            )


def filter_complete_kozak_sequences(input_dna_fasta, output_filtered_fasta):
    """
    Step 6: Screen complete linker DNA sequences for an in-frame Kozak motif (5'-C[AG]CCATGG-3').

    Selection criteria (without truncating the linker sequence):
    1. Contains the motif C[AG]CCATGG (checked across all occurrences via finditer).
    2. Upstream length before 'RCC' (match.start() + 1) is a multiple of 3 (in-frame ATG).
    3. Length from 'ATG' to the end of the sequence is a multiple of 3.
    """
    kozak_pattern = re.compile(r"C[AG]CCATGG", re.IGNORECASE)
    filtered_records = []
    skipped_count = 0

    for record in SeqIO.parse(input_dna_fasta, "fasta"):
        seq_str = str(record.seq)
        valid_match = None

        for match in kozak_pattern.finditer(seq_str):
            upstream_len = match.start() + 1
            if upstream_len % 3 != 0:
                continue

            atg_pos = match.start() + 4
            downstream_total_len = len(seq_str) - atg_pos
            if downstream_total_len % 3 != 0:
                continue

            valid_match = (upstream_len, downstream_total_len)
            break

        if valid_match is not None:
            upstream_len, downstream_total_len = valid_match
            orig_desc = record.description
            extra_info = (
                f"Passed Kozak filter (RCC upstream len={upstream_len}, "
                f"ATG downstream len={downstream_total_len - 3}), full sequence kept"
            )
            record.description = f"{orig_desc} | {extra_info}" if orig_desc else extra_info
            filtered_records.append(record)
        else:
            skipped_count += 1

    SeqIO.write(filtered_records, output_filtered_fasta, "fasta")
    print(
        f"[Step 6/6] Kozak screening complete: {len(filtered_records)} passed, "
        f"{skipped_count} skipped -> {output_filtered_fasta}"
    )


def main():
    args = parse_args()
    os.makedirs(args.out, exist_ok=True)

    clean_fasta = os.path.join(args.out, f"{args.prefix}_clean_proteins.fasta")
    output_aa = os.path.join(args.out, f"{args.prefix}_mtp_domain_linkers.fasta")
    output_dna = os.path.join(args.out, f"{args.prefix}_mtp_domain_linkers_dna.fasta")
    output_kozak_dna = os.path.join(args.out, f"{args.prefix}_kozak_full_sequences.fasta")

    print("=== Starting Linker Extraction & In-Frame Kozak Screening Pipeline ===\n")
    clean_fasta_headers(args.protein, clean_fasta)
    cdd_starts = parse_cdd_results(args.cdd)
    mtp_ends = parse_targetp_results(args.targetp)
    print()

    cds_file = args.cds if args.cds else None
    extract_regions(
        fasta_file=clean_fasta,
        cds_file=cds_file,
        domain_starts_dict=cdd_starts,
        mtp_ends_dict=mtp_ends,
        out_aa_fasta=output_aa,
        out_dna_fasta=output_dna,
        require_mtp=args.require_mtp,
    )

    if cds_file:
        print()
        filter_complete_kozak_sequences(output_dna, output_kozak_dna)
    else:
        print("\n[Step 6/6] Skipped: no CDS FASTA file provided.")

    print("\n=== Pipeline Finished ===")


if __name__ == "__main__":
    main()
