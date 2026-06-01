#!/usr/bin/env python3

import argparse
import gzip
import os
import pysam
import re
import subprocess
import sys


def main():
    parser = argparse.ArgumentParser(
        description="Directed ONT read walking between two anchor regions"
    )

    parser.add_argument("--reads", required=True, help="Input reads (FASTQ/FASTQ.GZ)")
    parser.add_argument("--reference", required=True, help="Reference genome (FASTA)")
    parser.add_argument("--anchorA", required=True, help="Anchor A region (Chr:start-end)")
    parser.add_argument("--anchorB", required=True, help="Anchor B region (Chr:start-end)")
    parser.add_argument("--output_dir", required=True, help="Output directory")

    parser.add_argument(
        "--direction",
        required=True,
        choices=["forward", "reverse"],
        help="Extension direction"
    )

    parser.add_argument("--threads", type=int, default=4)

    parser.add_argument(
        "--check_anchors_unique",
        action="store_true",
        help="Check whether anchors are unique in the reference genome"
    )

    args = parser.parse_args()

    walk(
        reads=args.reads,
        anchorA=args.anchorA,
        anchorB=args.anchorB,
        reference=args.reference,
        outdir=args.output_dir,
        direction=args.direction,
        threads=args.threads,
        check_unique=args.check_anchors_unique
    )

# Logging + execution

def run_cmd(cmd, step):
    print(f"[INFO] {step}")
    print(f"[CMD] {cmd}")
    if subprocess.call(cmd, shell=True) != 0:
        print(f"[ERROR] Failed at: {step}")
        sys.exit(1)

# Mapping

def map_reads(ref, reads, prefix, threads):

    sam_file = f"{prefix}.sam"
    bam_file = f"{prefix}.bam"
    sorted_bam = f"{prefix}.sorted.bam"

    # Generate SAM with proper headers
    run_cmd(
        f"minimap2 -t {threads} -a --secondary=no --sam-hit-only -x map-ont {ref} {reads} > {sam_file}",
        "Mapping (SAM generation)"
    )

    # Sanity check: ensure SAM is not empty and has header
    with open(sam_file) as f:
        first_line = f.readline()
        if not first_line.startswith("@"):
            print("[ERROR] SAM file missing header. minimap2 output likely corrupted.")
            sys.exit(1)

    # Convert SAM into BAM
    run_cmd(
        f"samtools view -b {sam_file} > {bam_file}",
        "SAM→BAM conversion"
    )

    # Sort + index
    run_cmd(
        f"samtools sort {bam_file} -o {sorted_bam}",
        "Sorting BAM"
    )

    run_cmd(
        f"samtools index {sorted_bam}",
        "Indexing BAM"
    )

    return sorted_bam, sam_file

# Anchor extraction

def extract_region(reference_fasta, region_str, output_fasta):
    """
    Extract a genomic region (Chr:start-end) into a FASTA file.
    """
    chrom, coords = region_str.split(":")
    start, end = map(int, coords.split("-"))

    # samtools uses 1-based inclusive coordinates
    cmd = f"samtools faidx {reference_fasta} {chrom}:{start}-{end} > {output_fasta}"
    run_cmd(cmd, f"Extracting region {region_str}")

    return output_fasta

# Anchor uniqueness check

def check_anchor_uniqueness(anchor_fasta, reference_fasta, label, log_path):
    """
    Check if anchor maps uniquely to the reference genome.
    Logs results to file.
    """

    paf = f"{label}_uniqueness.paf"

    # PAF is better than SAM for counting mappings (lighter, no header issues)
    run_cmd(
        f"minimap2 -x map-ont {reference_fasta} {anchor_fasta} > {paf}",
        f"Checking uniqueness for {label}"
    )

    alignments = []

    with open(paf) as f:
        for line in f:
            fields = line.strip().split("\t")
            qlen = int(fields[1])
            qstart = int(fields[2])
            qend = int(fields[3])
            strand = fields[4]
            tname = fields[5]
            tstart = int(fields[7])
            tend = int(fields[8])
            matches = int(fields[9])
            aln_len = int(fields[10])

            identity = matches / aln_len if aln_len > 0 else 0
            coverage = (qend - qstart) / qlen if qlen > 0 else 0

            alignments.append((tname, tstart, tend, identity, coverage))

    # Apply meaningful filters (important for repeats)
    filtered = [
        a for a in alignments
        if a[3] >= 0.9 and a[4] >= 0.8
    ]

    with open(log_path, "a") as log:
        log.write(f"{label}\n")
        log.write(f"Total_alignments: {len(alignments)}\n")
        log.write(f"High_quality_alignments: {len(filtered)}\n")

        for a in filtered:
            log.write(f"{a}\n")

        if len(filtered) > 1:
            log.write("WARNING: anchor is not unique\n\n")
        else:
            log.write("OK: anchor appears unique\n\n")

# Consensus with racon

def run_racon(reads, sam, ref, out_fa, threads):
    run_cmd(f"racon -t {threads} {reads} {sam} {ref} > {out_fa}", "Racon consensus")

# Anchor detection

def detect_anchor(consensus, anchor):
    sam = "anchor_check.sam"
    run_cmd(f"minimap2 -x asm5 {consensus} {anchor} > {sam}", "Anchor check")

    with open(sam) as f:
        for line in f:
            if not line.startswith("@"):
                return True
    return False

# Utility functions

def extract_trimmed_reads_and_sam(bam_path, ref_fasta, output_fastq, output_sam, direction):
    """
    Extract trimmed reads and corresponding SAM entries directly from BAM and reference.
    """
    bam = pysam.AlignmentFile(bam_path, "rb")
    ref = pysam.FastaFile(ref_fasta)
    
    out_fastq = open(output_fastq, "w")
    out_sam = pysam.AlignmentFile(output_sam, "w", template=bam)
    
    kept = 0
    for aln in bam:
        if aln.is_unmapped or aln.is_secondary or aln.is_supplementary:
            continue
        if aln.query_alignment_length < 500:
            continue
        
        read_len = aln.query_length
        seq = aln.query_sequence
        qual = aln.query_qualities
        
        if seq is None:
            continue
            
        # Get aligned region bounds
        qstart = aln.query_alignment_start
        qend = aln.query_alignment_end
        is_reverse = aln.is_reverse
        
        # Determine overhang length
        if direction == "forward":
            if not is_reverse:
                overhang_len = read_len - qend
            else:
                overhang_len = qstart
        elif direction == "reverse":
            if not is_reverse:
                overhang_len = qstart
            else:
                overhang_len = read_len - qend
        else:
            raise ValueError("Direction must be forward or reverse")
        
        if overhang_len < 500:
            continue
        
        # Trim read
        if direction == "forward":
            if not is_reverse:
                trimmed_seq = seq[qstart:]
                trimmed_qual = qual[qstart:] if qual else None
            else:
                trimmed_seq = seq[:qend]
                trimmed_qual = qual[:qend] if qual else None
        else:  # reverse
            if not is_reverse:
                trimmed_seq = seq[:qend]
                trimmed_qual = qual[:qend] if qual else None
            else:
                trimmed_seq = seq[qstart:]
                trimmed_qual = qual[qstart:] if qual else None
        
        # Write FASTQ
        qual_str = pysam.qualities_to_qualitystring(trimmed_qual) if trimmed_qual is not None else "*"
        out_fastq.write(f"@{aln.query_name}\n{trimmed_seq}\n+\n{qual_str}\n")
        
        # Create trimmed alignment for SAM
        new_aln = pysam.AlignedSegment()
        new_aln.query_name = aln.query_name
        new_aln.query_sequence = trimmed_seq
        new_aln.query_qualities = trimmed_qual
        new_aln.flag = aln.flag
        new_aln.reference_id = aln.reference_id
        new_aln.reference_start = aln.reference_start
        new_aln.mapping_quality = aln.mapping_quality
        
        # Build trimmed CIGAR
        new_cigar = []
        qpos = 0
        query_consumed = 0
        
        for op, length in aln.cigartuples:
            if op in (0, 1, 4, 7, 8):  # M, I, S, =, X - query-consuming operations
                op_start = qpos
                op_end = qpos + length
                
                if op_end <= qstart or op_start >= qend:
                    # Completely outside - skip
                    pass
                else:
                    # Partial or complete overlap
                    keep_start = max(op_start, qstart)
                    keep_end = min(op_end, qend)
                    keep_len = keep_end - keep_start
                    if keep_len > 0:
                        new_cigar.append((op, keep_len))
                        query_consumed += keep_len
                qpos += length
            else:
                # Non-query-consuming operations (D, N, H, P) - keep as is
                new_cigar.append((op, length))
        
        # Verify CIGAR matches sequence length
        if query_consumed != len(trimmed_seq):
            print(f"[WARNING] CIGAR length {query_consumed} != seq length {len(trimmed_seq)} for {aln.query_name}, skipping")
            continue
        
        new_aln.cigartuples = new_cigar
        new_aln.set_tags(aln.get_tags())
        
        out_sam.write(new_aln)
        kept += 1
    
    out_fastq.close()
    out_sam.close()
    bam.close()
    ref.close()
    
    print(f"[INFO] Extracted {kept} trimmed reads")
    return kept

def open_fastq(path):
    """
    Open FASTQ file transparently (supports .gz and uncompressed).
    """
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "r")

# Main loop

def walk(
    reads,
    anchorA,
    anchorB,
    reference,
    outdir,
    direction,
    threads=4,
    max_iter=30,
    check_unique=False
):

    os.makedirs(outdir, exist_ok=True)

    log_file = os.path.join(outdir, "anchor_uniqueness.log")

    consensus = os.path.join(outdir, "consensus_0.fasta")
    anchorA_fa = os.path.join(outdir, "anchorA.fasta")
    anchorB_fa = os.path.join(outdir, "anchorB.fasta")

    extract_region(reference, anchorA, anchorA_fa)
    extract_region(reference, anchorB, anchorB_fa)

    if check_unique:
        check_anchor_uniqueness(anchorA_fa, reference, "AnchorA", log_file)
        check_anchor_uniqueness(anchorB_fa, reference, "AnchorB", log_file)

    run_cmd(f"cp {anchorA_fa} {consensus}", "Initialize consensus")

    for i in range(1, max_iter + 1):

        print(f"\n[INFO] ==== Iteration {i} ====")

        prefix = os.path.join(outdir, f"iter{i}")

        bam, sam = map_reads(consensus, reads, prefix, threads)

        overhang_fastq = os.path.join(outdir, f"iter{i}_overhangs.fastq")
        filtered_sam = os.path.join(outdir, f"iter{i}_filtered.sam")

        n = extract_trimmed_reads_and_sam(bam, consensus, overhang_fastq, filtered_sam, direction)

        if n == 0:
            print("[INFO] No extending reads. Stopping.")
            break

        new_consensus = os.path.join(outdir, f"consensus_{i}.fasta")

        run_racon(overhang_fastq, filtered_sam, consensus, new_consensus, threads)

        consensus = new_consensus

        if detect_anchor(consensus, anchorB_fa):
            print("[INFO] Anchor B reached. Bridging complete.")
            break

    print("\n[INFO] Finished.")
    print(f"[OUTPUT] Final consensus: {consensus}")
    print(f"[OUTPUT] BAM files: {outdir}")

# Entry point

if __name__ == "__main__":
    main()
