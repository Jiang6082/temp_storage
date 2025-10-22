#!/usr/bin/env python3
"""
FASTQ Sequence Beginning/Ending Analysis Script
Analyzes FASTQ files to check for specific sequences at the beginning and end of combined reads
Note: For all "b" (ending) sequences, the script searches for their reverse complement
"""

import argparse
import sys
from collections import defaultdict, Counter

def parse_arguments():
    """Parse command line arguments"""
    parser = argparse.ArgumentParser(
        description='Analyze FASTQ files for specific beginning and ending sequences',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog='''
Example usage:
  python script.py "Analysis_Title" file1.fastq file2.fastq \\
    "condition1" ATCGATCG GCTAGCTA \\
    "condition2" TAGCTAGA CGATCGAT \\
    "condition3" GCGCGCGC ATATATAT
    
  Each condition has two sequences:
    - The 'a' sequence (first) should appear at the beginning of reads
    - The 'b' sequence (second) should appear at the end of reads
    
  IMPORTANT: The script searches for the REVERSE COMPLEMENT of all 'b' sequences
             when looking for endings. This is because ending sequences are often
             provided in their original orientation but need to be RC'd for matching.
        '''
    )
    
    parser.add_argument('title', help='Title for the analysis (output file will be title.txt)')
    parser.add_argument('file1', help='First FASTQ file (R1 - forward reads)')
    parser.add_argument('file2', help='Second FASTQ file (R2 - reverse reads)')
    
    # Parse remaining arguments as condition groups
    parser.add_argument('condition_data', nargs='+', 
                        help='Condition name followed by beginning and ending sequences')
    
    parser.add_argument('--max-hamming', type=int, default=0, 
                        help='Maximum hamming distance for sequence matching (default: 0 for exact match)')
    parser.add_argument('--ending-length', type=int, default=8,
                        help='Length of ending sequences to analyze when no matches found (default: 8)')
    
    args = parser.parse_args()
    
    # Parse condition data into structured format
    conditions = []
    i = 0
    while i < len(args.condition_data):
        if i + 2 >= len(args.condition_data):
            parser.error(f"Incomplete condition data. Each condition needs a name and two sequences.")
        
        condition_name = args.condition_data[i]
        seq_beginning = args.condition_data[i + 1]
        seq_ending = args.condition_data[i + 2]
        
        # Validate sequences contain only DNA characters
        for seq in [seq_beginning, seq_ending]:
            if not all(c in 'ACGTN' for c in seq.upper()):
                parser.error(f"Sequence '{seq}' contains non-DNA characters")
        
        conditions.append({
            'name': condition_name,
            'seq_beginning': seq_beginning.upper(),
            'seq_ending': seq_ending.upper()
        })
        
        i += 3
    
    if not conditions:
        parser.error("No conditions provided")
    
    args.conditions = conditions
    return args

def reverse_complement(seq):
    """Return reverse complement of a DNA sequence"""
    complement = {'A': 'T', 'T': 'A', 'G': 'C', 'C': 'G', 'N': 'N'}
    return ''.join(complement.get(base, base) for base in seq[::-1])

def hamming_distance(s1, s2):
    """Calculate Hamming distance between two strings of equal length"""
    if len(s1) != len(s2):
        return float('inf')
    return sum(c1 != c2 for c1, c2 in zip(s1, s2))

def read_sequences(filename):
    """Read sequences from FASTQ file"""
    sequences = []
    try:
        with open(filename, 'r') as f:
            lines = f.readlines()
            
        # Check if it's FASTQ format (starts with @)
        if lines and lines[0].startswith('@'):
            # FASTQ format: every 4th line starting from line 2 (index 1)
            for i in range(1, len(lines), 4):
                if i < len(lines):
                    sequences.append(lines[i].strip())
        else:
            print(f"Error: {filename} does not appear to be in FASTQ format")
            sys.exit(1)
    except Exception as e:
        print(f"Error reading {filename}: {e}")
        sys.exit(1)
    
    return sequences

def check_sequence_beginning(seq, target, max_hamming=0):
    """Check if sequence starts with target sequence"""
    if len(seq) < len(target):
        return False
    
    start_seq = seq[:len(target)]
    if hamming_distance(start_seq, target) <= max_hamming:
        return True
    return False

def check_sequence_ending(seq, target, max_hamming=0):
    """Check if sequence ends with target sequence"""
    if len(seq) < len(target):
        return False
    
    end_seq = seq[-len(target):]
    if hamming_distance(end_seq, target) <= max_hamming:
        return True
    return False

def combine_sequences(seq1, seq2_rc, overlap_strip=68):
    """Combine R1 and reverse complement of R2 with overlap handling"""
    # Strip overlap from R2_rc (same as in original script)
    if len(seq2_rc) >= overlap_strip + 1:
        combined_seq = seq1 + seq2_rc[overlap_strip:]
    else:
        combined_seq = seq1 + seq2_rc
    
    return combined_seq

def analyze_actual_endings(sequences, ending_length=8):
    """Analyze the actual endings present in a list of sequences"""
    ending_counter = Counter()
    
    for seq in sequences:
        if len(seq) >= ending_length:
            ending = seq[-ending_length:]
            ending_counter[ending] += 1
    
    return ending_counter

def analyze_sequences(sequences1, sequences2, conditions, max_hamming=0, ending_length=8):
    """Analyze sequences for beginning and ending patterns"""
    if len(sequences1) != len(sequences2):
        print(f"Error: Files have different number of sequences")
        return None
    
    print(f"Processing {len(sequences1)} sequence pairs...")
    
    # Combine sequences
    combined_sequences = []
    for seq1, seq2 in zip(sequences1, sequences2):
        seq2_rc = reverse_complement(seq2)
        combined_seq = combine_sequences(seq1, seq2_rc)
        combined_sequences.append(combined_seq)
    
    print(f"Created {len(combined_sequences)} combined sequences")
    
    # Prepare all beginning and ending sequences
    # Note: For endings, we use reverse complement of "b" sequences
    all_beginnings = []
    all_endings = []
    
    for condition in conditions:
        # For beginnings: use sequences as-is
        all_beginnings.append({
            'name': f"{condition['name']}_beginning",
            'seq': condition['seq_beginning'],
            'original_seq': condition['seq_beginning'],
            'condition': condition['name'],
            'is_rc': False
        })
        # "b" sequences can also be used as beginnings (use RC for consistency)
        all_beginnings.append({
            'name': f"{condition['name']}_ending",
            'seq': reverse_complement(condition['seq_ending']),
            'original_seq': condition['seq_ending'],
            'condition': condition['name'],
            'is_rc': True
        })
        
        # For endings: use "a" sequences as-is, but RC of "b" sequences
        all_endings.append({
            'name': f"{condition['name']}_beginning",
            'seq': condition['seq_beginning'],
            'original_seq': condition['seq_beginning'],
            'condition': condition['name'],
            'is_rc': False
        })
        all_endings.append({
            'name': f"{condition['name']}_ending",
            'seq': reverse_complement(condition['seq_ending']),  # Use RC for "b" sequences
            'original_seq': condition['seq_ending'],
            'condition': condition['name'],
            'is_rc': True
        })
    
    # Analyze each beginning sequence
    beginning_results = []
    
    for beginning in all_beginnings:
        seq_desc = f"{beginning['seq']} (RC of {beginning['original_seq']})" if beginning['is_rc'] else beginning['seq']
        print(f"Analyzing sequences starting with {beginning['name']} ({seq_desc})...")
        
        # Find all sequences that start with this beginning
        matching_sequences = []
        for seq in combined_sequences:
            if check_sequence_beginning(seq, beginning['seq'], max_hamming):
                matching_sequences.append(seq)
        
        total_matches = len(matching_sequences)
        total_percentage = (total_matches / len(combined_sequences)) * 100 if combined_sequences else 0
        
        # For these matching sequences, check all possible endings
        ending_stats = []
        total_with_matching_ending = 0
        
        for ending in all_endings:
            ending_count = 0
            for seq in matching_sequences:
                if check_sequence_ending(seq, ending['seq'], max_hamming):
                    ending_count += 1
            
            ending_percentage = (ending_count / total_matches) * 100 if total_matches > 0 else 0
            ending_stats.append({
                'name': ending['name'],
                'count': ending_count,
                'percentage': ending_percentage
            })
            total_with_matching_ending += ending_count
        
        # If few or no matching endings, analyze what the actual endings are
        actual_endings_analysis = None
        if total_matches > 0 and total_with_matching_ending < total_matches * 0.1:  # Less than 10% have matching endings
            actual_endings = analyze_actual_endings(matching_sequences, ending_length)
            actual_endings_analysis = actual_endings.most_common(10)
        
        beginning_results.append({
            'beginning': beginning['name'],
            'beginning_seq': beginning['seq'],
            'original_seq': beginning['original_seq'],
            'is_rc': beginning['is_rc'],
            'total_matches': total_matches,
            'total_percentage': total_percentage,
            'ending_stats': ending_stats,
            'actual_endings': actual_endings_analysis
        })
    
    # Analyze each ending sequence (new addition)
    ending_results = []
    
    for ending in all_endings:
        seq_desc = f"{ending['seq']} (RC of {ending['original_seq']})" if ending['is_rc'] else ending['seq']
        print(f"Analyzing sequences ending with {ending['name']} ({seq_desc})...")
        
        # Find all sequences that end with this ending
        matching_sequences = []
        for seq in combined_sequences:
            if check_sequence_ending(seq, ending['seq'], max_hamming):
                matching_sequences.append(seq)
        
        total_matches = len(matching_sequences)
        total_percentage = (total_matches / len(combined_sequences)) * 100 if combined_sequences else 0
        
        # For these matching sequences, check all possible beginnings
        beginning_stats = []
        total_with_matching_beginning = 0
        
        for beginning in all_beginnings:
            beginning_count = 0
            for seq in matching_sequences:
                if check_sequence_beginning(seq, beginning['seq'], max_hamming):
                    beginning_count += 1
            
            beginning_percentage = (beginning_count / total_matches) * 100 if total_matches > 0 else 0
            beginning_stats.append({
                'name': beginning['name'],
                'count': beginning_count,
                'percentage': beginning_percentage
            })
            total_with_matching_beginning += beginning_count
        
        # If few or no matching beginnings, analyze what the actual beginnings are
        actual_beginnings_analysis = None
        if total_matches > 0 and total_with_matching_beginning < total_matches * 0.1:  # Less than 10% have matching beginnings
            # Analyze actual beginnings (using same length as endings for consistency)
            beginning_counter = Counter()
            for seq in matching_sequences:
                if len(seq) >= ending_length:
                    beginning_seq = seq[:ending_length]
                    beginning_counter[beginning_seq] += 1
            actual_beginnings_analysis = beginning_counter.most_common(10)
        
        ending_results.append({
            'ending': ending['name'],
            'ending_seq': ending['seq'],
            'original_seq': ending['original_seq'],
            'is_rc': ending['is_rc'],
            'total_matches': total_matches,
            'total_percentage': total_percentage,
            'beginning_stats': beginning_stats,
            'actual_beginnings': actual_beginnings_analysis
        })
    
    return beginning_results, ending_results, len(combined_sequences)

def write_results(beginning_results, ending_results, total_sequences, conditions, title, args):
    """Write analysis results to file"""
    output_filename = f"{title}.txt"
    
    with open(output_filename, 'w') as f:
        # Write header
        f.write(f"FASTQ Beginning/Ending Sequence Analysis\n")
        f.write("=" * 80 + "\n\n")
        f.write(f"Analysis Title: {title}\n")
        f.write(f"Input Files:\n")
        f.write(f"  R1: {args.file1}\n")
        f.write(f"  R2: {args.file2}\n")
        f.write(f"Total sequence pairs processed: {total_sequences}\n")
        f.write(f"Maximum hamming distance: {args.max_hamming}\n")
        f.write(f"Ending analysis length: {args.ending_length}\n\n")
        
        # Write condition information
        f.write("Conditions and Sequences:\n")
        f.write("-" * 40 + "\n")
        for condition in conditions:
            f.write(f"  {condition['name']}:\n")
            f.write(f"    Beginning sequence (a): {condition['seq_beginning']}\n")
            f.write(f"    Ending sequence (b): {condition['seq_ending']}\n")
            f.write(f"    Ending sequence RC (searched): {reverse_complement(condition['seq_ending'])}\n")
        f.write("\n")
        
        # Write beginning analysis results
        f.write("PART 1: BEGINNING SEQUENCE ANALYSIS\n")
        f.write("=" * 80 + "\n")
        f.write("(For each beginning sequence, showing what endings are found)\n\n")
        
        for result in beginning_results:
            if result['is_rc']:
                f.write(f"{result['beginning']} (searching for RC: {result['beginning_seq']}, original: {result['original_seq']}):\n")
            else:
                f.write(f"{result['beginning']} (sequence: {result['beginning_seq']}):\n")
            f.write(f"  Total reads with this beginning: {result['total_matches']} ({result['total_percentage']:.2f}%)\n")
            
            if result['total_matches'] > 0:
                f.write(f"  \n  Ending sequence distribution:\n")
                
                # Sort endings by count for better readability
                sorted_endings = sorted(result['ending_stats'], 
                                       key=lambda x: x['count'], 
                                       reverse=True)
                
                has_matching_endings = False
                for ending in sorted_endings:
                    if ending['count'] > 0:  # Only show endings with at least one match
                        has_matching_endings = True
                        f.write(f"    {ending['count']} reads ({ending['percentage']:.2f}%) have {ending['name']} as ending\n")
                
                # Show count of reads with no matching ending
                total_with_ending = sum(e['count'] for e in result['ending_stats'])
                no_ending_match = result['total_matches'] - total_with_ending
                if no_ending_match > 0:
                    no_ending_percentage = (no_ending_match / result['total_matches']) * 100
                    f.write(f"    {no_ending_match} reads ({no_ending_percentage:.2f}%) have no matching ending from the provided sequences\n")
                
                # If there are actual endings analysis (when few/no matches), show them
                if result['actual_endings']:
                    f.write(f"\n  Top 10 actual endings found (length {args.ending_length}):\n")
                    for i, (ending_seq, count) in enumerate(result['actual_endings'], 1):
                        percentage = (count / result['total_matches']) * 100
                        f.write(f"    {i}. {ending_seq}: {count} reads ({percentage:.2f}%)\n")
            else:
                f.write(f"  No sequences found with this beginning.\n")
            
            f.write("\n" + "-" * 60 + "\n\n")
        
        # Write ending analysis results
        f.write("\nPART 2: ENDING SEQUENCE ANALYSIS\n")
        f.write("=" * 80 + "\n")
        f.write("(For each ending sequence, showing what beginnings are found)\n\n")
        
        for result in ending_results:
            if result['is_rc']:
                f.write(f"{result['ending']} (searching for RC: {result['ending_seq']}, original: {result['original_seq']}):\n")
            else:
                f.write(f"{result['ending']} (sequence: {result['ending_seq']}):\n")
            f.write(f"  Total reads with this ending: {result['total_matches']} ({result['total_percentage']:.2f}%)\n")
            
            if result['total_matches'] > 0:
                f.write(f"  \n  Beginning sequence distribution:\n")
                
                # Sort beginnings by count for better readability
                sorted_beginnings = sorted(result['beginning_stats'], 
                                         key=lambda x: x['count'], 
                                         reverse=True)
                
                has_matching_beginnings = False
                for beginning in sorted_beginnings:
                    if beginning['count'] > 0:  # Only show beginnings with at least one match
                        has_matching_beginnings = True
                        f.write(f"    {beginning['count']} reads ({beginning['percentage']:.2f}%) have {beginning['name']} as beginning\n")
                
                # Show count of reads with no matching beginning
                total_with_beginning = sum(b['count'] for b in result['beginning_stats'])
                no_beginning_match = result['total_matches'] - total_with_beginning
                if no_beginning_match > 0:
                    no_beginning_percentage = (no_beginning_match / result['total_matches']) * 100
                    f.write(f"    {no_beginning_match} reads ({no_beginning_percentage:.2f}%) have no matching beginning from the provided sequences\n")
                
                # If there are actual beginnings analysis (when few/no matches), show them
                if result['actual_beginnings']:
                    f.write(f"\n  Top 10 actual beginnings found (length {args.ending_length}):\n")
                    for i, (beginning_seq, count) in enumerate(result['actual_beginnings'], 1):
                        percentage = (count / result['total_matches']) * 100
                        f.write(f"    {i}. {beginning_seq}: {count} reads ({percentage:.2f}%)\n")
            else:
                f.write(f"  No sequences found with this ending.\n")
            
            f.write("\n" + "-" * 60 + "\n\n")
        
        # Write summary statistics
        f.write("\nSUMMARY STATISTICS:\n")
        f.write("=" * 80 + "\n")
        
        # Summary by condition
        for condition in conditions:
            f.write(f"\nCondition: {condition['name']}\n")
            f.write("-" * 40 + "\n")
            
            # Find stats for this condition's sequences
            beginning_name = f"{condition['name']}_beginning"
            ending_name = f"{condition['name']}_ending"
            
            # Stats when used as beginning
            for result in beginning_results:
                if result['beginning'] == beginning_name:
                    f.write(f"  {condition['name']}_beginning as start: {result['total_matches']} reads ({result['total_percentage']:.2f}%)\n")
                if result['beginning'] == ending_name:
                    f.write(f"  {condition['name']}_ending as start: {result['total_matches']} reads ({result['total_percentage']:.2f}%)\n")
            
            # Stats when used as ending
            for result in ending_results:
                if result['ending'] == beginning_name:
                    f.write(f"  {condition['name']}_beginning as end: {result['total_matches']} reads ({result['total_percentage']:.2f}%)\n")
                if result['ending'] == ending_name:
                    f.write(f"  {condition['name']}_ending as end: {result['total_matches']} reads ({result['total_percentage']:.2f}%)\n")
    
    print(f"\nResults written to: {output_filename}")
    return output_filename

def main():
    args = parse_arguments()
    
    print(f"\nFASTQ Beginning/Ending Sequence Analysis")
    print("=" * 50)
    print(f"Analysis title: {args.title}")
    print(f"Input files: {args.file1}, {args.file2}")
    print(f"Number of conditions: {len(args.conditions)}")
    print(f"Max hamming distance: {args.max_hamming}")
    print(f"Ending analysis length: {args.ending_length}\n")
    
    # Read sequences
    print("Reading FASTQ files...")
    sequences1 = read_sequences(args.file1)
    sequences2 = read_sequences(args.file2)
    
    print(f"Read {len(sequences1)} sequences from {args.file1}")
    print(f"Read {len(sequences2)} sequences from {args.file2}")
    
    # Perform analysis
    print("\nPerforming sequence analysis...")
    beginning_results, ending_results, total_sequences = analyze_sequences(
        sequences1, sequences2, args.conditions, args.max_hamming, args.ending_length
    )
    
    if beginning_results is None:
        print("Analysis failed.")
        sys.exit(1)
    
    # Write results
    print("\nWriting results...")
    output_file = write_results(beginning_results, ending_results, total_sequences, 
                               args.conditions, args.title, args)
    
    print(f"\nAnalysis complete!")
    print(f"Results saved to: {output_file}")
    
    # Print brief summary to console
    print("\nBrief Summary:")
    print("-" * 40)
    for condition in args.conditions:
        print(f"{condition['name']}:")
        print(f"  Beginning seq (a): {condition['seq_beginning']}")
        print(f"  Ending seq (b): {condition['seq_ending']}")
        print(f"  Ending seq RC (searched): {reverse_complement(condition['seq_ending'])}")

if __name__ == "__main__":
    main()