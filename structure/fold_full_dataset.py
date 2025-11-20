#!/usr/bin/env python3
"""
Fold FASTA sequences using UNAfold-style processing
"""

import argparse
import subprocess
import os
import sys
import time

try:
    import RNA
    VIENNARNA_AVAILABLE = True
except ImportError:
    VIENNARNA_AVAILABLE = False

def unafold_fold_sequence(sequence, seq_id, temperature=37.0):
    """
    Fold a single DNA sequence using DNA-specific parameters.
    Uses ViennaRNA Python bindings with DNA parameters.
    Returns the dot-bracket notation and energy.
    """
    try:
        if VIENNARNA_AVAILABLE:
            # Use ViennaRNA Python bindings with DNA parameters
            try:
                # Load DNA parameters (Mathews 2004)
                RNA.params_load_DNA_Mathews2004()
            except:
                try:
                    # Fallback to Mathews 1999 DNA parameters
                    RNA.params_load_DNA_Mathews1999()
                except:
                    print(f"Warning: Could not load DNA parameters for sequence {seq_id}")
                    return None, None, None
            
            # Set temperature
            RNA.md.temperature = temperature
            
            # Fold the DNA sequence
            structure, energy = RNA.fold(sequence)
            
            return sequence, structure, f"{energy:.2f}"
        else:
            # Fallback to RNAfold with DNA parameters
            fold_result = subprocess.run(['RNAfold', '--noPS', '--paramFile=DNA', f'--temp={temperature}'], 
                                       input=f">sequence_{seq_id}\n{sequence}\n", 
                                       text=True, capture_output=True, timeout=30)
            
            if fold_result.returncode != 0:
                return None, None, None
            
            # Parse output
            output_lines = fold_result.stdout.strip().split('\n')
            if len(output_lines) >= 3:
                line_parts = output_lines[2].split()
                dot_bracket = line_parts[0]
                energy = "N/A"
                for part in line_parts:
                    if part.startswith('(') and part.endswith(')'):
                        energy = part.strip('()')
                        break
                
                return sequence, dot_bracket, energy
            else:
                return None, None, None
            
    except Exception as e:
        print(f"Error folding sequence {seq_id}: {e}")
        return None, None, None

def simple_fold(sequence):
    """Fallback simple DNA secondary structure prediction"""
    dna = sequence
    structure = ['.'] * len(dna)
    energy = 0.0
    
    for i in range(len(dna)):
        for j in range(i + 4, len(dna)):
            if ((dna[i] == 'A' and dna[j] == 'T') or
                (dna[i] == 'T' and dna[j] == 'A') or
                (dna[i] == 'G' and dna[j] == 'C') or
                (dna[i] == 'C' and dna[j] == 'G')):
                if structure[i] == '.' and structure[j] == '.':
                    structure[i] = '('
                    structure[j] = ')'
                    energy -= 2.0
    
    return ''.join(structure), energy

def main():
    parser = argparse.ArgumentParser(
        description="Fold FASTA sequences using UNAfold-style processing",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  python fold_full_dataset.py input.fasta
  python fold_full_dataset.py input.fasta --output output_folded.fasta
  python fold_full_dataset.py input.fasta --output results/folded.fasta --temp 25
        """
    )
    
    parser.add_argument('input_fasta', help='Input FASTA file with sequences to fold')
    parser.add_argument('--output', '-o', default=None,
                       help='Output FASTA file (default: input_name_folded.fasta)')
    parser.add_argument('--temp', type=float, default=37.0,
                       help='Folding temperature in Celsius (default: 37.0)')
    parser.add_argument('--force', action='store_true',
                       help='Overwrite output file if it exists')
    
    args = parser.parse_args()
    
    # Set input file
    input_file = args.input_fasta
    
    # Set output file
    if args.output:
        output_file = args.output
    else:
        # Generate output filename from input
        base_name = os.path.splitext(input_file)[0]
        output_file = f"{base_name}_folded.fasta"
    
    # Check if input file exists
    if not os.path.exists(input_file):
        print(f"Error: Input file '{input_file}' not found.")
        sys.exit(1)
    
    # Check if output file exists and handle overwrite
    if os.path.exists(output_file) and not args.force:
        print(f"Error: Output file '{output_file}' already exists.")
        print("Use --force to overwrite or specify a different output file with --output")
        sys.exit(1)
    
    print(f"Folding sequences from: {input_file}")
    print(f"Output file: {output_file}")
    print(f"Folding temperature: {args.temp}°C")
    print("=" * 70)
    
    # Check if ViennaRNA Python bindings are available
    print(f"ViennaRNA Python bindings available: {VIENNARNA_AVAILABLE}")
    if VIENNARNA_AVAILABLE:
        print("Using DNA-specific folding parameters (Mathews 2004)")
        use_rnafold = True
    else:
        # Check if RNAfold is available as fallback
        try:
            result = subprocess.run(['RNAfold', '--version'], capture_output=True, text=True, timeout=5)
            use_rnafold = result.returncode == 0
            print(f"RNAfold available: {use_rnafold}")
            if use_rnafold:
                print("Using DNA parameters with RNAfold command-line tool")
        except:
            use_rnafold = False
            print("RNAfold not available, using simple structure prediction")
    
    sequences_processed = 0
    sequences_folded = 0
    failed_folds = 0
    
    start_time = time.time()
    
    with open(input_file, 'r') as infile, open(output_file, 'w') as outfile:
        current_header = None
        current_sequence = ""
        
        for line in infile:
            line = line.strip()
            
            if line.startswith('>'):
                # Process previous sequence if exists
                if current_header and current_sequence:
                    sequences_processed += 1
                    
                    if use_rnafold:
                        # UNAFold-style folding
                        original_seq, dot_bracket, energy = unafold_fold_sequence(current_sequence, sequences_processed, args.temp)
                        
                        if original_seq and dot_bracket:
                            sequences_folded += 1
                        else:
                            failed_folds += 1
                            # Use simple prediction as fallback
                            dot_bracket, energy = simple_fold(current_sequence)
                            energy = f"{energy:.2f}"
                    else:
                        # Simple structure prediction
                        dot_bracket, energy = simple_fold(current_sequence)
                        energy = f"{energy:.2f}"
                        sequences_folded += 1
                    
                    # Write header
                    outfile.write(f"{current_header}\n")
                    # Write sequence
                    outfile.write(f"{current_sequence}\n")
                    # Write structure
                    outfile.write(f"{dot_bracket}\n")
                    # Write energy
                    outfile.write(f"Energy: {energy} kcal/mol\n")
                    
                    # Progress update every 1000 sequences
                    if sequences_processed % 1000 == 0:
                        elapsed = time.time() - start_time
                        rate = sequences_processed / elapsed if elapsed > 0 else 0
                        print(f"  Progress: {sequences_processed} sequences processed "
                              f"({sequences_folded} successfully folded) - "
                              f"Rate: {rate:.1f} seq/s")
                
                # Start new sequence
                current_header = line
                current_sequence = ""
            else:
                current_sequence += line
        
        # Process last sequence
        if current_header and current_sequence:
            sequences_processed += 1
            
            if use_rnafold:
                # UNAFold-style folding
                original_seq, dot_bracket, energy = unafold_fold_sequence(current_sequence, sequences_processed, args.temp)
                
                if original_seq and dot_bracket:
                    sequences_folded += 1
                else:
                    failed_folds += 1
                    # Use simple prediction as fallback
                    dot_bracket, energy = simple_fold(current_sequence)
                    energy = f"{energy:.2f}"
            else:
                # Simple structure prediction
                dot_bracket, energy = simple_fold(current_sequence)
                energy = f"{energy:.2f}"
                sequences_folded += 1
            
            # Write header
            outfile.write(f"{current_header}\n")
            # Write sequence
            outfile.write(f"{current_sequence}\n")
            # Write structure
            outfile.write(f"{dot_bracket}\n")
            # Write energy
            outfile.write(f"Energy: {energy} kcal/mol\n")
    
    total_time = time.time() - start_time
    
    print(f"\n" + "=" * 70)
    print(f"Folding completed!")
    print(f"Total time: {total_time:.1f} seconds")
    print(f"Sequences processed: {sequences_processed}")
    print(f"Successfully folded: {sequences_folded}")
    print(f"Failed folds: {failed_folds}")
    print(f"Success rate: {sequences_folded/sequences_processed*100:.1f}%")
    print(f"Output written to: {output_file}")
    
    # Show file size
    if os.path.exists(output_file):
        file_size = os.path.getsize(output_file) / 1024 / 1024
        print(f"Output file size: {file_size:.1f} MB")
        
        # Show sample of results
        print(f"\nSample results (first 3 sequences):")
        with open(output_file, 'r') as f:
            lines = f.readlines()
            for i in range(0, min(12, len(lines)), 4):  # Each sequence takes 4 lines
                if i + 3 < len(lines):
                    header = lines[i].strip()
                    sequence = lines[i+1].strip()
                    structure = lines[i+2].strip()
                    energy = lines[i+3].strip()
                    print(f"  {header}")
                    print(f"  Sequence: {sequence[:50]}...")
                    print(f"  Structure: {structure[:50]}...")
                    print(f"  {energy}")
                    print()

if __name__ == "__main__":
    main()

