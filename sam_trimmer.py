#!/usr/bin/env python3

"""
Trim SAM alignments to keep extensions in one direction and generate corresponding SAM + FASTQ.
"""

import argparse

def parse_sam_header(sam_file):
    """Extract header lines from SAM file."""
    header = []
    for line in sam_file:
        if line.startswith('@'):
            header.append(line)
        else:
            break
    return header

def reverse_complement(seq):
    """Get reverse complement of a DNA sequence."""
    complement = {'A': 'T', 'T': 'A', 'C': 'G', 'G': 'C', 'N': 'N',
                  'a': 't', 't': 'a', 'c': 'g', 'g': 'c', 'n': 'n'}
    return ''.join(complement.get(base, base) for base in reversed(seq))

def trim_alignment(read_name, flag, ref_name, pos, mapq, cigar, rnext, pnext, tlen, seq, qual, keep_direction='right'):
    """
    Trim alignment to keep only one side of the reference.
    keep_direction: 'right' keeps reference start to end of read (extensions on right)
                    'left' keeps reference start to start of read (extensions on left)
    Returns updated SAM fields and trimmed sequence/qual, or None if read should be discarded.
    """
    # Parse CIGAR string
    cigar_ops = []
    i = 0
    while i < len(cigar):
        j = i
        while j < len(cigar) and cigar[j].isdigit():
            j += 1
        length = int(cigar[i:j])
        op = cigar[j]
        cigar_ops.append((length, op))
        i = j + 1
    
    # Calculate alignment boundaries
    ref_pos = pos - 1  # Convert to 0-based
    read_pos = 0
    
    # First pass: find alignment boundaries
    for length, op in cigar_ops:
        if op == 'M' or op == '=' or op == 'X':
            ref_pos += length
            read_pos += length
        elif op == 'I':
            read_pos += length
        elif op == 'D':
            ref_pos += length
        elif op == 'S':
            read_pos += length
        elif op == 'H':
            pass  # Hard clip, ignore for now
    
    # Determine which part to keep based on direction
    if keep_direction == 'right':
        # Keep from reference start to read end (right extensions)
        # This means we trim left side if read extends left of reference
        
        # Find where reference alignment starts
        ref_pos_reset = pos - 1
        ref_matches = []
        read_matches = []
        
        # Get the aligned positions
        ref_current = ref_pos_reset
        read_current = 0
        
        for length, op in cigar_ops:
            if op == 'M' or op == '=' or op == 'X':
                for i in range(length):
                    ref_matches.append(ref_current + i)
                    read_matches.append(read_current + i)
                ref_current += length
                read_current += length
            elif op == 'I':
                read_current += length
            elif op == 'D':
                ref_current += length
            elif op == 'S':
                read_current += length
        
        if not ref_matches:
            return None
        
        # Find the first reference match position
        first_ref_match = min(ref_matches)
        first_read_match = read_matches[ref_matches.index(first_ref_match)]
        
        # Trim everything before the first reference match
        trim_start = first_read_match
        
        # Extract trimmed sequence and quality
        trimmed_seq = seq[trim_start:]
        trimmed_qual = qual[trim_start:]
        
        # Update CIGAR: all operations become M (match)
        new_cigar = f"{len(trimmed_seq)}M"
        
        # Update position (POS) to the first matching reference position
        new_pos = first_ref_match + 1
        
        # Update TLEN (template length)
        new_tlen = len(trimmed_seq)
        
    else:  # keep_direction == 'left'
        # Keep from read start to reference end (left extensions)
        # This means we trim right side if read extends right of reference
        
        # Find where reference alignment ends
        ref_pos_reset = pos - 1
        ref_matches = []
        read_matches = []
        
        ref_current = ref_pos_reset
        read_current = 0
        
        for length, op in cigar_ops:
            if op == 'M' or op == '=' or op == 'X':
                for i in range(length):
                    ref_matches.append(ref_current + i)
                    read_matches.append(read_current + i)
                ref_current += length
                read_current += length
            elif op == 'I':
                read_current += length
            elif op == 'D':
                ref_current += length
            elif op == 'S':
                read_current += length
        
        if not ref_matches:
            return None
        
        # Find the last reference match position
        last_ref_match = max(ref_matches)
        last_read_match = read_matches[ref_matches.index(last_ref_match)]
        
        # Trim everything after the last reference match
        trim_end = last_read_match + 1
        
        # Extract trimmed sequence and quality
        trimmed_seq = seq[:trim_end]
        trimmed_qual = qual[:trim_end]
        
        # Update CIGAR
        new_cigar = f"{len(trimmed_seq)}M"
        new_pos = pos  # Position unchanged
        new_tlen = len(trimmed_seq)
    
    # Update flag to indicate not paired (simplify) and remove secondary/supplementary flags if needed
    new_flag = flag & ~0x1  # Remove paired flag
    new_flag = new_flag & ~0x100  # Remove secondary alignment flag
    new_flag = new_flag & ~0x800  # Remove supplementary flag
    
    return (read_name, new_flag, ref_name, new_pos, mapq, new_cigar, 
            '*', 0, new_tlen, trimmed_seq, trimmed_qual)

def process_sam(sam_input, sam_output, fastq_output, keep_direction='right'):
    """Process SAM file and write trimmed SAM + FASTQ."""
    # Read SAM header and alignments
    with open(sam_input, 'r') as sam_file:
        header = parse_sam_header(sam_file)
        
        # Write output files
        with open(sam_output, 'w') as sam_out, open(fastq_output, 'w') as fastq_out:
            # Write SAM header
            for header_line in header:
                sam_out.write(header_line)
            
            # Process alignments
            for line in sam_file:
                fields = line.strip().split('\t')
                if len(fields) < 11:
                    continue
                
                read_name = fields[0]
                flag = int(fields[1])
                ref_name = fields[2]
                pos = int(fields[3])
                mapq = int(fields[4])
                cigar = fields[5]
                rnext = fields[6]
                pnext = int(fields[7])
                tlen = int(fields[8])
                seq = fields[9]
                qual = fields[10]
                
                # Optional extra fields (keep them if present)
                extra_fields = fields[11:] if len(fields) > 11 else []
                
                # Check if read is unmapped
                if flag & 0x4:
                    continue
                
                # Trim alignment
                trimmed = trim_alignment(read_name, flag, ref_name, pos, mapq, 
                                        cigar, rnext, pnext, tlen, seq, qual, 
                                        keep_direction)
                
                if trimmed:
                    (trimmed_name, trimmed_flag, trimmed_ref, trimmed_pos, 
                     trimmed_mapq, trimmed_cigar, trimmed_rnext, trimmed_pnext, 
                     trimmed_tlen, trimmed_seq, trimmed_qual) = trimmed
                    
                    # Write to SAM
                    sam_out.write(f"{trimmed_name}\t{trimmed_flag}\t{trimmed_ref}\t"
                                 f"{trimmed_pos}\t{trimmed_mapq}\t{trimmed_cigar}\t"
                                 f"{trimmed_rnext}\t{trimmed_pnext}\t{trimmed_tlen}\t"
                                 f"{trimmed_seq}\t{trimmed_qual}")
                    
                    # Write extra fields if they exist
                    if extra_fields:
                        sam_out.write("\t" + "\t".join(extra_fields))
                    sam_out.write("\n")
                    
                    # Write to FASTQ
                    fastq_out.write(f"@{trimmed_name}\n")
                    fastq_out.write(f"{trimmed_seq}\n")
                    fastq_out.write("+\n")
                    fastq_out.write(f"{trimmed_qual}\n")

def main():
    parser = argparse.ArgumentParser(description='Trim SAM alignments and generate trimmed SAM + FASTQ')
    parser.add_argument('-i', '--input', required=True, help='Input SAM file')
    parser.add_argument('-s', '--sam-output', required=True, help='Output trimmed SAM file')
    parser.add_argument('-f', '--fastq-output', required=True, help='Output FASTQ file')
    parser.add_argument('-d', '--direction', choices=['left', 'right'], default='right',
                       help='Direction to keep extensions (right: keep right extensions, left: keep left extensions)')
    
    args = parser.parse_args()
    
    process_sam(args.input, args.sam_output, args.fastq_output, args.direction)
    print(f"Processed {args.input}")
    print(f"  -> Trimmed SAM: {args.sam_output}")
    print(f"  -> Trimmed FASTQ: {args.fastq_output}")
    print(f"  -> Keeping {args.direction} extensions")

if __name__ == '__main__':
    main()