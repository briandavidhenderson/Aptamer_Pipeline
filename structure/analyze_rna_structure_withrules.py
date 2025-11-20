#!/usr/bin/env python3
"""
RNA Secondary Structure Analysis Script

Analyzes RNA secondary structures from FASTA files with dot-bracket notation
using the forgi package. Generates comprehensive visualizations of structural
complexity including junction distributions and structural element analysis.
"""

import argparse
import os
import sys
import re
from pathlib import Path
from typing import List, Tuple, Dict, Any, Optional
from collections import Counter, defaultdict
import warnings

# Set matplotlib backend BEFORE importing pyplot to avoid GUI issues
import matplotlib
matplotlib.use('Agg')  # Non-interactive backend

import matplotlib.pyplot as plt
import matplotlib.patches as patches
import numpy as np
import seaborn as sns
from tqdm import tqdm

try:
    import forgi.graph.bulge_graph as fgb
    import forgi.visual.mplotlib as fvm
    FORGI_AVAILABLE = True
except ImportError:
    FORGI_AVAILABLE = False
    print("Error: forgi package not installed. Please install with: pip install forgi")
    sys.exit(1)


def parse_fasta(fasta_path: str, max_seqs: int = None, sampling: str = 'random', seed: int = 42) -> List[Tuple[str, str, str, float]]:
    """
    Parse FASTA file with 4-line format: header, sequence, dot-bracket, energy.
    
    Args:
        fasta_path: Path to FASTA file
        max_seqs: Maximum number of sequences to process (None for all)
        sampling: Sampling method ('random' or 'top')
        seed: Random seed for reproducible sampling
    
    Returns:
        List of tuples: (header, sequence, dot_bracket, energy)
    """
    sequences = []
    
    with open(fasta_path, 'r') as f:
        lines = f.readlines()
    
    # Process in chunks of 4 lines
    for i in range(0, len(lines), 4):
        if i + 3 < len(lines):
            header = lines[i].strip()
            sequence = lines[i + 1].strip()
            dot_bracket = lines[i + 2].strip()
            energy_line = lines[i + 3].strip()
            
            # Extract energy value with more robust parsing
            try:
                # First try the standard "Energy: -XX.XX kcal/mol" format
                energy_match = re.search(r'Energy:\s*([-\d.]+)', energy_line)
                if energy_match:
                    energy = float(energy_match.group(1))
                else:
                    # Try to find any number that looks like an energy value
                    # Look for negative numbers or numbers in parentheses
                    energy_patterns = [
                        r'\(([-\d.]+)\)',  # Numbers in parentheses
                        r'([-\d.]+)\s*kcal/mol',  # Numbers followed by kcal/mol
                        r'([-\d.]+)',  # Any number as fallback
                    ]
                    
                    energy = 0.0
                    for pattern in energy_patterns:
                        match = re.search(pattern, energy_line)
                        if match:
                            try:
                                energy = float(match.group(1))
                                break
                            except ValueError:
                                continue
                    
                    if energy == 0.0:
                        print(f"Warning: Could not parse energy from line: {energy_line}")
            except ValueError:
                print(f"Warning: Could not parse energy from line: {energy_line}")
                energy = 0.0
            
            sequences.append((header, sequence, dot_bracket, energy))
        elif i < len(lines):  # Handle incomplete entries
            print(f"Warning: Incomplete entry at line {i+1}, skipping...")
    
    # Apply sampling if requested
    if max_seqs and max_seqs < len(sequences):
        if sampling == 'random':
            import random
            random.seed(seed)
            sequences = random.sample(sequences, max_seqs)
        elif sampling == 'top':
            # Sort by energy (most negative = best) and take top N
            sequences = sorted(sequences, key=lambda x: x[3])[:max_seqs]
        else:
            raise ValueError("Sampling method must be 'random' or 'top'")
    
    return sequences


def validate_dot_bracket(dot_bracket: str) -> bool:
    """
    Quick validation of dot-bracket notation for balanced parentheses.
    
    Args:
        dot_bracket: Dot-bracket notation string
        
    Returns:
        True if valid, False otherwise
    """
    count = 0
    for char in dot_bracket:
        if char == '(':
            count += 1
        elif char == ')':
            count -= 1
            if count < 0:
                return False
    return count == 0


def is_stem_stable(bg: fgb.BulgeGraph, stem_element: str, min_pairs: int = 3) -> bool:
    """
    Check if a stem has at least min_pairs consecutive base pairs.
    
    Args:
        bg: BulgeGraph object
        stem_element: Stem element identifier (e.g., 's0')
        min_pairs: Minimum number of base pairs required for stability (default: 3)
        
    Returns:
        True if stem has at least min_pairs base pairs, False otherwise
    """
    try:
        # Get stem length (number of base pairs)
        stem_length = bg.stem_length(stem_element)
        return stem_length >= min_pairs
    except Exception:
        return False


def is_hairpin_stable(bg: fgb.BulgeGraph, hairpin_element: str, min_stem_pairs: int = 4) -> bool:
    """
    Check if a hairpin's supporting stem has at least min_stem_pairs base pairs.
    
    Args:
        bg: BulgeGraph object
        hairpin_element: Hairpin element identifier (e.g., 'h0')
        min_stem_pairs: Minimum number of base pairs in supporting stem (default: 4)
        
    Returns:
        True if hairpin stem has at least min_stem_pairs base pairs, False otherwise
    """
    try:
        # Get connections to this hairpin (should include the stem)
        connections = bg.connections(hairpin_element)
        
        # Find connected stem elements
        stem_elements = [conn for conn in connections if conn[0] == 's']
        
        if not stem_elements:
            return False
        
        # Check if any connected stem meets the stability criteria
        for stem_elem in stem_elements:
            if is_stem_stable(bg, stem_elem, min_stem_pairs):
                return True
        
        return False
    except Exception:
        return False


def analyze_structure(sequence: str, dot_bracket: str) -> Dict[str, Any]:
    """
    Analyze RNA structure using forgi to extract structural elements.
    
    Args:
        sequence: RNA sequence
        dot_bracket: Dot-bracket notation
        
    Returns:
        Dictionary with structural element counts and types
    """
    try:
        # Validate dot-bracket notation
        if not validate_dot_bracket(dot_bracket):
            print(f"Warning: Unbalanced parentheses in dot-bracket notation")
            return {
                'junctions': defaultdict(int),
                'hairpins': 0,
                'stable_hairpins': 0,
                'unstable_hairpins': 0,
                'interior_loops': 0,
                'bulges': 0,
                'stems': 0,
                'stable_stems': 0,
                'unstable_stems': 0,
                'total_elements': 0,
                'max_junction_order': 0,
                'structure_valid': False,
                'hairpin_stability': [],
                'error': 'Unbalanced parentheses'
            }
        
        # Create BulgeGraph from dot-bracket notation
        bg = fgb.BulgeGraph.from_dotbracket(dot_bracket, sequence)
        
        # Initialize counters
        structure_data = {
            'junctions': defaultdict(int),  # 3J, 4J, 5J, etc.
            'hairpins': 0,
            'stable_hairpins': 0,
            'unstable_hairpins': 0,
            'interior_loops': 0,
            'bulges': 0,
            'stems': 0,
            'stable_stems': 0,
            'unstable_stems': 0,
            'total_elements': 0,
            'max_junction_order': 0,
            'structure_valid': True,
            'element_sequences': {},  # Store element-level sequences
            'hairpin_stability': []  # List of booleans indicating stability for each hairpin
        }
        
        # Count different element types with proper junction mapping
        max_order_candidates = []
        
        # First pass: count basic elements and collect multiloop info
        multiloops = []
        for elem in bg.defines:
            et = elem[0]  # element type: 'h','i','b','s','m','f', etc.
            
            # Extract element sequences
            try:
                element_seq = bg.get_define_seq_str(elem)
                structure_data['element_sequences'][elem] = element_seq
            except:
                structure_data['element_sequences'][elem] = "N/A"
            
            if et == 'h':
                # Hairpin loop → 1J (one helix enters the loop)
                structure_data['hairpins'] += 1
                
                # Check hairpin stability
                is_stable = is_hairpin_stable(bg, elem)
                structure_data['hairpin_stability'].append(is_stable)
                if is_stable:
                    structure_data['stable_hairpins'] += 1
                else:
                    structure_data['unstable_hairpins'] += 1
                
                structure_data['junctions']['1J'] += 1
                max_order_candidates.append(1)
                
            elif et in ('i', 'b'):
                # Interior loops and bulges → 2J (two helices)
                if et == 'i':
                    structure_data['interior_loops'] += 1
                else:
                    structure_data['bulges'] += 1
                structure_data['junctions']['2J'] += 1
                max_order_candidates.append(2)
                
            elif et == 'm':
                # Multi-branch loop - store for detailed analysis
                multiloops.append(elem)
                    
            elif et == 's':
                # Stem
                structure_data['stems'] += 1
                
                # Check stem stability
                is_stable = is_stem_stable(bg, elem)
                if is_stable:
                    structure_data['stable_stems'] += 1
                else:
                    structure_data['unstable_stems'] += 1
            # Note: Skip 'f' (external loop) as it's not counted as a junction
        
        # Second pass: analyze multiloops to find true junction orders
        # Each multiloop is a separate junction - count stems directly connected to it
        for elem in bg.defines:
            if elem[0] == 'm':  # multiloop element
                try:
                    # Get all connections to this multiloop
                    connections = bg.connections(elem)
                    
                    # Count ONLY stems directly connected to this multiloop
                    stem_connections = [conn for conn in connections if conn[0] == 's']
                    junction_order = len(stem_connections)
                    
                    # Count ALL multiloops as junctions (including 2J)
                    if junction_order >= 2:
                        structure_data['junctions'][f'{junction_order}J'] += 1
                        max_order_candidates.append(junction_order)
                    
                except Exception as e:
                    print(f"Error analyzing multiloop {elem}: {e}")
        
        # Calculate total elements
        structure_data['total_elements'] = (
            structure_data['hairpins'] + 
            structure_data['interior_loops'] + 
            structure_data['bulges'] + 
            structure_data['stems'] + 
            sum(structure_data['junctions'].values())
        )
        
        # Max junction order across the structure (default 0 if no loops parsed)
        if max_order_candidates:
            structure_data['max_junction_order'] = max(max_order_candidates)
        else:
            structure_data['max_junction_order'] = 0
        
        return structure_data
        
    except Exception as e:
        # Return empty structure for failed parsing
        print(f"Warning: Failed to parse structure - {str(e)}")
        return {
            'junctions': defaultdict(int),
            'hairpins': 0,
            'stable_hairpins': 0,
            'unstable_hairpins': 0,
            'interior_loops': 0,
            'bulges': 0,
            'stems': 0,
            'stable_stems': 0,
            'unstable_stems': 0,
            'total_elements': 0,
            'max_junction_order': 0,
            'structure_valid': False,
            'hairpin_stability': [],
            'error': str(e)
        }


def save_element_sequences(stats: Dict[str, Any], output_dir: str):
    """Save element-level sequences to a text file."""
    element_file = os.path.join(output_dir, 'element_sequences.txt')
    
    with open(element_file, 'w') as f:
        f.write("Element-Level Sequences Analysis\n")
        f.write("=" * 50 + "\n\n")
        
        for seq_idx, (header, sequence, dot_bracket, energy) in enumerate(stats.get('all_sequences', [])):
            f.write(f"Sequence {seq_idx + 1}: {header}\n")
            f.write(f"Full sequence: {sequence}\n")
            f.write(f"Structure: {dot_bracket}\n")
            f.write(f"Energy: {energy} kcal/mol\n")
            
            # Get element sequences for this sequence
            element_sequences = stats.get('element_sequences', {}).get(seq_idx, {})
            if element_sequences:
                f.write("Element sequences:\n")
                for elem_id, elem_seq in element_sequences.items():
                    f.write(f"  {elem_id}: {elem_seq}\n")
            else:
                f.write("  No element sequences available\n")
            
            f.write("\n" + "-" * 50 + "\n\n")
    
    print(f"Element sequences saved to: {element_file}")


def parse_hairpin_export_spec(spec: str) -> List[int]:
    """Parse hairpin export specification string into list of hairpin counts.
    
    Examples:
        "4H" -> [4]
        "4H,5H,6H" -> [4, 5, 6]
        "3H-6H" -> [3, 4, 5, 6]
        "4H,5H-7H" -> [4, 5, 6, 7]
    """
    hairpin_counts = []
    
    # Split by comma to handle multiple specifications
    parts = spec.split(',')
    
    for part in parts:
        part = part.strip()
        
        if '-' in part:
            # Handle range specification (e.g., "3H-6H")
            try:
                start_str, end_str = part.split('-')
                start = int(start_str.replace('H', ''))
                end = int(end_str.replace('H', ''))
                hairpin_counts.extend(range(start, end + 1))
            except ValueError:
                print(f"Warning: Invalid range specification '{part}', skipping...")
        else:
            # Handle single specification (e.g., "4H")
            try:
                count = int(part.replace('H', ''))
                hairpin_counts.append(count)
            except ValueError:
                print(f"Warning: Invalid hairpin specification '{part}', skipping...")
    
    return sorted(list(set(hairpin_counts)))  # Remove duplicates and sort


def export_hairpin_sequences(stats: Dict[str, Any], hairpin_counts: List[int], output_dir: str, include_unstable: bool = False) -> None:
    """Export sequences with specific hairpin counts to FASTA file."""
    if not hairpin_counts:
        print("No valid hairpin counts specified for export")
        return
    
    # Filter sequences by hairpin count and stability
    filtered_sequences = []
    hairpin_distribution = stats.get('hairpins', {}).get('distribution', [])
    stable_hairpin_distribution = stats.get('hairpins', {}).get('stable_distribution', [])
    all_sequences = stats.get('all_sequences', [])
    
    if len(hairpin_distribution) != len(all_sequences):
        print("Warning: Hairpin distribution length mismatch with sequences")
        return
    
    for i, (header, sequence, dot_bracket, energy) in enumerate(all_sequences):
        if i < len(hairpin_distribution):
            # Get stable hairpin count for this sequence
            stable_hairpins = stable_hairpin_distribution[i] if i < len(stable_hairpin_distribution) else 0
            
            # Filter by stable hairpin count (not total hairpin count)
            if stable_hairpins in hairpin_counts:
                if not include_unstable:
                    # Only export sequences with the specified number of stable hairpins
                    filtered_sequences.append((header, sequence, dot_bracket, energy))
                else:
                    # Export all sequences matching stable hairpin count
                    filtered_sequences.append((header, sequence, dot_bracket, energy))
    
    if not filtered_sequences:
        print(f"No sequences found with hairpin counts: {hairpin_counts}")
        return
    
    # Create output filename
    hairpin_str = "_".join([f"{count}H" for count in hairpin_counts])
    stability_suffix = "all" if include_unstable else "stable"
    output_file = os.path.join(output_dir, f'hairpin_{hairpin_str}_{stability_suffix}_sequences.fasta')
    
    # Write filtered sequences to FASTA file
    with open(output_file, 'w') as f:
        for header, sequence, dot_bracket, energy in filtered_sequences:
            f.write(f"{header}\n")
            f.write(f"{sequence}\n")
            f.write(f"{dot_bracket}\n")
            f.write(f"{energy:.2f}\n")
    
    print(f"Exported {len(filtered_sequences)} sequences with stable hairpin counts {hairpin_counts} to: {output_file}")
    
    # Print summary statistics
    from collections import Counter
    stable_hairpin_counter = Counter([stable_hairpin_distribution[i] for i in range(len(stable_hairpin_distribution)) 
                                     if i < len(all_sequences) and stable_hairpin_distribution[i] in hairpin_counts])
    
    print("Export summary (by stable hairpin count):")
    for count in sorted(stable_hairpin_counter.keys()):
        print(f"  {count} stable hairpins: {stable_hairpin_counter[count]} sequences")


def plot_structure_examples(stats: Dict[str, Any], output_dir: str):
    """Generate 2D RNA structure visualizations showing examples of each junction class and hairpin types."""
    print("Generating structure example visualizations...")
    
    # Group sequences by their max junction order
    junction_examples = defaultdict(list)
    hairpin_examples = defaultdict(list)
    
    # Collect examples from all sequences
    print(f"Processing {len(stats.get('all_sequences', []))} sequences for structure examples...")
    processed_count = 0
    error_count = 0
    
    for seq_idx, (header, sequence, dot_bracket, energy) in enumerate(stats.get('all_sequences', [])):
        try:
            bg = fgb.BulgeGraph.from_dotbracket(dot_bracket, sequence)
            
            # Skip the slow pre-testing - handle errors during actual plotting
            
            # Get max junction order for this sequence - CORRECTED LOGIC
            max_junction_order = 0
            hairpin_count = 0
            
            for elem in bg.defines:
                et = elem[0]
                if et == 'h':
                    hairpin_count += 1
                    max_junction_order = max(max_junction_order, 1)
                elif et in ('i', 'b'):
                    max_junction_order = max(max_junction_order, 2)
                elif et == 'm':
                    # Count stems connected to this multiloop - CORRECTED
                    try:
                        connections = bg.connections(elem)
                        stem_connections = [conn for conn in connections if conn[0] == 's']
                        junction_order = len(stem_connections)
                        max_junction_order = max(max_junction_order, junction_order)
                    except:
                        pass
            
            # Classify by junction order
            junction_class = f'{max_junction_order}J' if max_junction_order > 0 else '0J'
            
            # Store examples (limit to 5 per class)
            if len(junction_examples[junction_class]) < 5:
                junction_examples[junction_class].append({
                    'header': header,
                    'sequence': sequence,
                    'dot_bracket': dot_bracket,
                    'energy': energy,
                    'bg': bg,
                    'max_junction_order': max_junction_order
                })
            
            # Store hairpin examples - ONLY STABLE STRUCTURES
            # Check if all hairpins in this structure are stable
            all_hairpins_stable = True
            if hairpin_count > 0:
                hairpin_elements = [elem for elem in bg.defines if elem[0] == 'h']
                for h_elem in hairpin_elements:
                    if not is_hairpin_stable(bg, h_elem, min_stem_pairs=4):
                        all_hairpins_stable = False
                        break
            
            # Only include if all hairpins are stable
            if all_hairpins_stable:
                hairpin_class = f'{hairpin_count}H'
                if len(hairpin_examples[hairpin_class]) < 5:
                    hairpin_examples[hairpin_class].append({
                        'header': header,
                        'sequence': sequence,
                        'dot_bracket': dot_bracket,
                        'energy': energy,
                        'bg': bg,
                        'hairpin_count': hairpin_count
                    })
            
            processed_count += 1
                
        except Exception as e:
            error_count += 1
            if error_count <= 5:  # Only print first 5 errors
                print(f"  Error processing sequence {seq_idx}: {str(e)[:100]}")
            continue
    
    print(f"Successfully processed {processed_count} sequences, skipped {error_count} problematic structures")
    
    # Debug: Print what we found
    print(f"Junction classes found: {list(junction_examples.keys())}")
    print(f"Hairpin classes found: {list(hairpin_examples.keys())}")
    
    # Create junction examples plot
    if junction_examples:
        plot_junction_examples(junction_examples, output_dir)
    else:
        print("Warning: No junction examples found for plotting")
    
    # Create hairpin examples plot
    if hairpin_examples:
        plot_hairpin_examples(hairpin_examples, output_dir)
    else:
        print("Warning: No hairpin examples found for plotting")


def plot_junction_examples(junction_examples: Dict[str, List], output_dir: str):
    """Plot examples of each junction class with robust error handling."""
    junction_classes = sorted(junction_examples.keys(), key=lambda x: int(x[:-1]) if x[:-1].isdigit() else 0)
    
    if not junction_classes:
        print("Warning: No junction examples found for plotting")
        return
    
    # Create figure with subplots
    n_classes = len(junction_classes)
    n_examples = 5
    fig, axes = plt.subplots(n_classes, n_examples, figsize=(20, 4 * n_classes))
    
    if n_classes == 1:
        axes = axes.reshape(1, -1)
    
    successful_plots = 0
    failed_plots = 0
    
    for class_idx, junction_class in enumerate(junction_classes):
        examples = junction_examples[junction_class]
        
        for example_idx in range(n_examples):
            ax = axes[class_idx, example_idx]
            
            if example_idx < len(examples):
                example = examples[example_idx]
                bg = example['bg']
                sequence = example['sequence']
                
                try:
                    fvm.plot_rna(bg, ax=ax, lighten=0.8, backbone_kwargs={'linewidth': 2})
                    ax.set_title(f'{junction_class} Example {example_idx + 1}\n'
                               f'Seq: {sequence[:20]}...\n'
                               f'Energy: {example["energy"]:.1f} kcal/mol',
                               fontsize=8)
                    ax.set_xlabel('')
                    ax.set_ylabel('')
                    successful_plots += 1
                except Exception as e:
                    ax.clear()
                    ax.text(0.5, 0.5, 'Visualization\nFailed', 
                           ha='center', va='center', transform=ax.transAxes, 
                           fontsize=10, color='red')
                    ax.set_title(f'{junction_class} Example {example_idx + 1}\n(Failed)',
                               fontsize=8)
                    failed_plots += 1
            else:
                ax.text(0.5, 0.5, 'No Example\nAvailable', ha='center', va='center', 
                       transform=ax.transAxes, fontsize=10, color='gray')
                ax.set_title(f'{junction_class} Example {example_idx + 1}\n(No Data)',
                           fontsize=8)
            
            ax.set_xticks([])
            ax.set_yticks([])
    
    print(f"Plot summary: {successful_plots} successful, {failed_plots} failed")
    
    plt.suptitle('RNA Structure Examples by Junction Class', fontsize=16, fontweight='bold')
    
    try:
        plt.tight_layout()
    except Exception as e:
        print(f"Warning: tight_layout failed: {str(e)[:100]}")
        try:
            plt.subplots_adjust(hspace=0.4, wspace=0.3, top=0.95)
        except:
            pass
    
    # Try multiple save strategies
    save_strategies = [
        {'dpi': 300, 'bbox_inches': 'tight', 'pad_inches': 0.1},
        {'dpi': 300},
        {'dpi': 150},
        {'dpi': 100, 'format': 'png'},
    ]
    
    saved = False
    for idx, kwargs in enumerate(save_strategies):
        try:
            output_path = os.path.join(output_dir, 'junction_structure_examples.png')
            plt.savefig(output_path, **kwargs)
            print(f"Junction structure examples saved successfully (strategy {idx + 1})")
            saved = True
            break
        except Exception as e:
            if idx < len(save_strategies) - 1:
                print(f"Save strategy {idx + 1} failed: {str(e)[:100]}, trying next...")
            else:
                print(f"All save strategies failed. Last error: {str(e)[:200]}")
    
    if not saved:
        try:
            import io
            from PIL import Image
            
            buf = io.BytesIO()
            fig.canvas.print_png(buf)
            buf.seek(0)
            
            img = Image.open(buf)
            output_path = os.path.join(output_dir, 'junction_structure_examples.png')
            img.save(output_path, 'PNG')
            print(f"Junction structure examples saved using PIL fallback method")
            buf.close()
        except Exception as final_e:
            print(f"Complete failure to save junction examples: {str(final_e)[:200]}")
            print("Skipping junction examples plot...")
    
    plt.close()


def plot_hairpin_examples(hairpin_examples: Dict[str, List], output_dir: str):
    """Plot examples of each hairpin count class with robust error handling."""
    try:
        hairpin_classes = sorted(hairpin_examples.keys(), key=lambda x: int(x[:-1]) if x[:-1].isdigit() else 0)
        
        if not hairpin_classes:
            print("Warning: No hairpin examples found for plotting")
            return
        
        print(f"Creating hairpin examples plot with classes: {hairpin_classes}")
    except Exception as e:
        print(f"Error in hairpin examples setup: {e}")
        return
    
    # Create figure with subplots
    n_classes = len(hairpin_classes)
    n_examples = 5
    fig, axes = plt.subplots(n_classes, n_examples, figsize=(20, 4 * n_classes))
    
    if n_classes == 1:
        axes = axes.reshape(1, -1)
    
    successful_plots = 0
    failed_plots = 0
    
    for class_idx, hairpin_class in enumerate(hairpin_classes):
        examples = hairpin_examples[hairpin_class]
        
        for example_idx in range(n_examples):
            ax = axes[class_idx, example_idx]
            
            if example_idx < len(examples):
                example = examples[example_idx]
                bg = example['bg']
                sequence = example['sequence']
                
                try:
                    # Use forgi's matplotlib visualization
                    fvm.plot_rna(bg, ax=ax, lighten=0.8, backbone_kwargs={'linewidth': 2})
                    ax.set_title(f'{hairpin_class} Example {example_idx + 1}\n'
                               f'Seq: {sequence[:20]}...\n'
                               f'Energy: {example["energy"]:.1f} kcal/mol',
                               fontsize=8)
                    ax.set_xlabel('')
                    ax.set_ylabel('')
                    print(f"  Successfully drew {hairpin_class} example {example_idx + 1}")
                    successful_plots += 1
                except Exception as e:
                    print(f"  Error drawing {hairpin_class} example {example_idx + 1}: {str(e)[:100]}")
                    # Clear the axis and show error message
                    ax.clear()
                    ax.text(0.5, 0.5, 'Visualization\nFailed', 
                           ha='center', va='center', transform=ax.transAxes, 
                           fontsize=10, color='red')
                    ax.set_title(f'{hairpin_class} Example {example_idx + 1}\n(Failed)',
                               fontsize=8)
                    failed_plots += 1
            else:
                ax.text(0.5, 0.5, 'No Example\nAvailable', ha='center', va='center', 
                       transform=ax.transAxes, fontsize=10, color='gray')
                ax.set_title(f'{hairpin_class} Example {example_idx + 1}\n(No Data)',
                           fontsize=8)
            
            ax.set_xticks([])
            ax.set_yticks([])
    
    print(f"Plot summary: {successful_plots} successful, {failed_plots} failed")
    
    plt.suptitle('RNA Structure Examples by Hairpin Count', fontsize=16, fontweight='bold')
    
    # Handle tight_layout errors gracefully
    try:
        plt.tight_layout()
    except Exception as e:
        print(f"Warning: tight_layout failed: {str(e)[:100]}")
        try:
            plt.subplots_adjust(hspace=0.4, wspace=0.3, top=0.95)
        except:
            pass
    
    # Try multiple save strategies
    save_strategies = [
        {'dpi': 300, 'bbox_inches': 'tight', 'pad_inches': 0.1},
        {'dpi': 300},
        {'dpi': 150},
        {'dpi': 100, 'format': 'png'},
    ]
    
    saved = False
    for idx, kwargs in enumerate(save_strategies):
        try:
            output_path = os.path.join(output_dir, 'hairpin_structure_examples.png')
            plt.savefig(output_path, **kwargs)
            print(f"Hairpin structure examples saved successfully (strategy {idx + 1})")
            saved = True
            break
        except Exception as e:
            if idx < len(save_strategies) - 1:
                print(f"Save strategy {idx + 1} failed: {str(e)[:100]}, trying next...")
            else:
                print(f"All save strategies failed. Last error: {str(e)[:200]}")
    
    if not saved:
        # Last resort: try to save just the figure canvas without rendering problematic elements
        try:
            import io
            from PIL import Image
            
            # Save to buffer
            buf = io.BytesIO()
            # Use the most basic renderer
            fig.canvas.print_png(buf)
            buf.seek(0)
            
            # Load and save with PIL
            img = Image.open(buf)
            output_path = os.path.join(output_dir, 'hairpin_structure_examples.png')
            img.save(output_path, 'PNG')
            print(f"Hairpin structure examples saved using PIL fallback method")
            buf.close()
        except Exception as final_e:
            print(f"Complete failure to save hairpin examples: {str(final_e)[:200]}")
            print("Skipping hairpin examples plot...")
    
    plt.close()


def collect_statistics(sequences: List[Tuple[str, str, str, float]]) -> Dict[str, Any]:
    """
    Collect structural statistics across all sequences.
    
    Args:
        sequences: List of parsed FASTA entries
        
    Returns:
        Dictionary with aggregated statistics
    """
    print("Analyzing RNA structures with forgi...")
    
    # Initialize counters
    all_junctions = defaultdict(int)
    all_hairpins = []
    all_stable_hairpins = []
    all_unstable_hairpins = []
    all_interior_loops = []
    all_bulges = []
    all_stems = []
    all_stable_stems = []
    all_unstable_stems = []
    all_total_elements = []
    max_junction_orders = []
    all_energies = []  # Collect energy values for histogram
    all_element_sequences = {}  # Store element sequences for each sequence
    
    # Per-sequence junction classification (for paper-style histograms)
    sequence_junction_classes = defaultdict(int)  # Count sequences by max junction order
    
    valid_structures = 0
    failed_structures = 0
    
    # Process each sequence
    for header, sequence, dot_bracket, energy in tqdm(sequences, desc="Processing sequences"):
        structure_data = analyze_structure(sequence, dot_bracket)
        
        if structure_data['structure_valid']:
            valid_structures += 1
            
            # Aggregate junction data
            for junction_type, count in structure_data['junctions'].items():
                all_junctions[junction_type] += count
            
            # Aggregate element counts
            all_hairpins.append(structure_data['hairpins'])
            all_stable_hairpins.append(structure_data['stable_hairpins'])
            all_unstable_hairpins.append(structure_data['unstable_hairpins'])
            all_interior_loops.append(structure_data['interior_loops'])
            all_bulges.append(structure_data['bulges'])
            all_stems.append(structure_data['stems'])
            all_stable_stems.append(structure_data['stable_stems'])
            all_unstable_stems.append(structure_data['unstable_stems'])
            all_total_elements.append(structure_data['total_elements'])
            max_junction_orders.append(structure_data['max_junction_order'])
            all_energies.append(energy)  # Collect energy values
            
            # Store element sequences for this sequence
            all_element_sequences[valid_structures - 1] = structure_data.get('element_sequences', {})
            
            # Classify sequence by max junction order (paper-style)
            max_order = structure_data['max_junction_order']
            if max_order > 0:
                sequence_junction_classes[f'{max_order}J'] += 1
            else:
                sequence_junction_classes['0J'] += 1
        else:
            failed_structures += 1
    
    # Calculate summary statistics
    stats = {
        'total_sequences': len(sequences),
        'valid_structures': valid_structures,
        'failed_structures': failed_structures,
        'success_rate': valid_structures / len(sequences) if sequences else 0,
        'junctions': dict(all_junctions),
        'hairpins': {
            'total': sum(all_hairpins),
            'mean': np.mean(all_hairpins) if all_hairpins else 0,
            'std': np.std(all_hairpins) if all_hairpins else 0,
            'distribution': all_hairpins,
            'stable_distribution': all_stable_hairpins,
            'unstable_distribution': all_unstable_hairpins,
            'total_stable': sum(all_stable_hairpins),
            'total_unstable': sum(all_unstable_hairpins)
        },
        'interior_loops': {
            'total': sum(all_interior_loops),
            'mean': np.mean(all_interior_loops) if all_interior_loops else 0,
            'std': np.std(all_interior_loops) if all_interior_loops else 0,
            'distribution': all_interior_loops
        },
        'bulges': {
            'total': sum(all_bulges),
            'mean': np.mean(all_bulges) if all_bulges else 0,
            'std': np.std(all_bulges) if all_bulges else 0,
            'distribution': all_bulges
        },
        'stems': {
            'total': sum(all_stems),
            'mean': np.mean(all_stems) if all_stems else 0,
            'std': np.std(all_stems) if all_stems else 0,
            'distribution': all_stems,
            'stable_distribution': all_stable_stems,
            'unstable_distribution': all_unstable_stems,
            'total_stable': sum(all_stable_stems),
            'total_unstable': sum(all_unstable_stems)
        },
        'total_elements': {
            'mean': np.mean(all_total_elements) if all_total_elements else 0,
            'std': np.std(all_total_elements) if all_total_elements else 0,
            'distribution': all_total_elements
        },
        'max_junction_orders': {
            'mean': np.mean(max_junction_orders) if max_junction_orders else 0,
            'std': np.std(max_junction_orders) if max_junction_orders else 0,
            'distribution': max_junction_orders
        },
        'energies': {
            'mean': np.mean(all_energies) if all_energies else 0,
            'std': np.std(all_energies) if all_energies else 0,
            'min': np.min(all_energies) if all_energies else 0,
            'max': np.max(all_energies) if all_energies else 0,
            'distribution': all_energies
        },
        'sequence_junction_classes': dict(sequence_junction_classes),
        'element_sequences': all_element_sequences,
        'all_sequences': sequences  # Store original sequences for element sequence output
    }
    
    return stats


def plot_hairpin_distribution(stats: Dict[str, Any], output_dir: str):
    """Generate dual-shaded bar plot of hairpin count distribution showing stable vs unstable."""
    plt.figure(figsize=(12, 8))
    
    # Get hairpin counts per sequence
    hairpin_counts = stats['hairpins']['distribution']
    stable_hairpins = stats['hairpins']['stable_distribution']
    unstable_hairpins = stats['hairpins']['unstable_distribution']
    
    if hairpin_counts:
        # Count occurrences of each hairpin count for total
        from collections import Counter
        hairpin_counter = Counter(hairpin_counts)
        
        # Count stable and unstable sequences for each hairpin count
        stable_counter = Counter()
        unstable_counter = Counter()
        
        # Process each sequence to determine if it has stable/unstable hairpins
        for i, (total_hairpins, stable_count, unstable_count) in enumerate(zip(hairpin_counts, stable_hairpins, unstable_hairpins)):
            if stable_count > 0:
                stable_counter[total_hairpins] += 1
            if unstable_count > 0:
                unstable_counter[total_hairpins] += 1
        
        # Sort by hairpin count
        sorted_counts = sorted(hairpin_counter.items())
        hairpin_values = [str(item[0]) for item in sorted_counts]
        total_counts = [item[1] for item in sorted_counts]
        stable_counts = [stable_counter.get(item[0], 0) for item in sorted_counts]
        unstable_counts = [unstable_counter.get(item[0], 0) for item in sorted_counts]
        
        # Create stacked bar chart
        bars_bottom = plt.bar(hairpin_values, stable_counts, color='coral', alpha=0.8, label='Stable Hairpins')
        bars_top = plt.bar(hairpin_values, unstable_counts, bottom=stable_counts, color='lightcoral', alpha=0.6, label='Unstable Hairpins')
        
        plt.xlabel('Number of Hairpins per Sequence', fontsize=12)
        plt.ylabel('Number of Sequences', fontsize=12)
        plt.title('Distribution of Hairpin Counts per Sequence (Stable vs Unstable)', fontsize=14, fontweight='bold')
        plt.xticks(rotation=45)
        plt.legend()
        
        # Add value labels on bars
        for i, (stable_count, unstable_count, total_count) in enumerate(zip(stable_counts, unstable_counts, total_counts)):
            if stable_count > 0:
                plt.text(i, stable_count/2, f'{stable_count}', ha='center', va='center', fontweight='bold', color='white')
            if unstable_count > 0:
                plt.text(i, stable_count + unstable_count/2, f'{unstable_count}', ha='center', va='center', fontweight='bold', color='darkred')
        
        plt.grid(axis='y', alpha=0.3)
        plt.tight_layout()
        plt.savefig(os.path.join(output_dir, 'hairpin_distribution.png'), dpi=300, bbox_inches='tight')
        plt.close()
    else:
        print("Warning: No hairpin data found for plotting")


def plot_structural_elements(stats: Dict[str, Any], output_dir: str):
    """Generate bar plot of structural element types."""
    plt.figure(figsize=(10, 8))
    
    element_types = ['Hairpins', 'Interior Loops', 'Bulges', 'Stems']
    totals = [
        stats['hairpins']['total'],
        stats['interior_loops']['total'],
        stats['bulges']['total'],
        stats['stems']['total']
    ]
    
    colors = ['#FF6B6B', '#4ECDC4', '#45B7D1', '#96CEB4']
    bars = plt.bar(element_types, totals, color=colors, alpha=0.8)
    
    plt.xlabel('Structural Element Type', fontsize=12)
    plt.ylabel('Total Count', fontsize=12)
    plt.title('Distribution of RNA Structural Elements', fontsize=14, fontweight='bold')
    
    # Add value labels on bars
    for bar, total in zip(bars, totals):
        plt.text(bar.get_x() + bar.get_width()/2, bar.get_height() + max(totals)*0.01,
                f'{total:,}', ha='center', va='bottom', fontweight='bold')
    
    plt.grid(axis='y', alpha=0.3)
    plt.tight_layout()
    plt.savefig(os.path.join(output_dir, 'structural_elements.png'), dpi=300, bbox_inches='tight')
    plt.close()


def plot_complexity_histogram(stats: Dict[str, Any], output_dir: str):
    """Generate histogram of structural complexity metrics."""
    fig, ((ax1, ax2), (ax3, ax4)) = plt.subplots(2, 2, figsize=(15, 12))
    
    # Total elements per sequence
    ax1.hist(stats['total_elements']['distribution'], bins=50, color='skyblue', alpha=0.7, edgecolor='black')
    ax1.set_xlabel('Total Structural Elements per Sequence')
    ax1.set_ylabel('Frequency')
    ax1.set_title('Distribution of Total Structural Elements')
    ax1.grid(alpha=0.3)
    
    # Hairpins per sequence
    ax2.hist(stats['hairpins']['distribution'], bins=30, color='lightcoral', alpha=0.7, edgecolor='black')
    ax2.set_xlabel('Hairpins per Sequence')
    ax2.set_ylabel('Frequency')
    ax2.set_title('Distribution of Hairpins per Sequence')
    ax2.grid(alpha=0.3)
    
    # Stems per sequence
    ax3.hist(stats['stems']['distribution'], bins=30, color='lightgreen', alpha=0.7, edgecolor='black')
    ax3.set_xlabel('Stems per Sequence')
    ax3.set_ylabel('Frequency')
    ax3.set_title('Distribution of Stems per Sequence')
    ax3.grid(alpha=0.3)
    
    # Max junction order per sequence
    ax4.hist(stats['max_junction_orders']['distribution'], bins=20, color='gold', alpha=0.7, edgecolor='black')
    ax4.set_xlabel('Maximum Junction Order per Sequence')
    ax4.set_ylabel('Frequency')
    ax4.set_title('Distribution of Maximum Junction Complexity')
    ax4.grid(alpha=0.3)
    
    plt.tight_layout()
    plt.savefig(os.path.join(output_dir, 'complexity_histogram.png'), dpi=300, bbox_inches='tight')
    plt.close()


def plot_energy_histogram(stats: Dict[str, Any], output_dir: str):
    """Generate histogram of folding energies."""
    plt.figure(figsize=(12, 8))
    
    energies = stats['energies']['distribution']
    if energies:
        plt.hist(energies, bins=50, color='purple', alpha=0.7, edgecolor='black')
        plt.xlabel('Folding Energy (kcal/mol)', fontsize=12)
        plt.ylabel('Frequency', fontsize=12)
        plt.title('Distribution of RNA Folding Energies', fontsize=14, fontweight='bold')
        plt.grid(alpha=0.3)
        
        # Add statistics text
        mean_energy = stats['energies']['mean']
        std_energy = stats['energies']['std']
        min_energy = stats['energies']['min']
        max_energy = stats['energies']['max']
        
        stats_text = f'Mean: {mean_energy:.2f} ± {std_energy:.2f}\nMin: {min_energy:.2f}\nMax: {max_energy:.2f}'
        plt.text(0.02, 0.98, stats_text, transform=plt.gca().transAxes, 
                verticalalignment='top', bbox=dict(boxstyle='round', facecolor='white', alpha=0.8))
        
        plt.tight_layout()
        plt.savefig(os.path.join(output_dir, 'energy_histogram.png'), dpi=300, bbox_inches='tight')
        plt.close()
    else:
        print("Warning: No energy data found for histogram")


def plot_energy_vs_hairpins(stats: Dict[str, Any], output_dir: str):
    """Generate scatter plot of energy vs hairpin count."""
    plt.figure(figsize=(12, 8))
    
    # Get energy and hairpin data
    energies = stats['energies']['distribution']
    hairpin_counts = stats['hairpins']['distribution']
    
    if energies and hairpin_counts and len(energies) == len(hairpin_counts):
        # Create scatter plot
        plt.scatter(hairpin_counts, energies, alpha=0.6, color='purple', s=30)
        
        # Add trend line
        z = np.polyfit(hairpin_counts, energies, 1)
        p = np.poly1d(z)
        plt.plot(sorted(set(hairpin_counts)), p(sorted(set(hairpin_counts))), "r--", alpha=0.8, linewidth=2)
        
        plt.xlabel('Number of Hairpins per Sequence', fontsize=12)
        plt.ylabel('Folding Energy (kcal/mol)', fontsize=12)
        plt.title('Energy vs Hairpin Count Relationship', fontsize=14, fontweight='bold')
        plt.grid(alpha=0.3)
        
        # Add correlation coefficient
        correlation = np.corrcoef(hairpin_counts, energies)[0, 1]
        plt.text(0.05, 0.95, f'Correlation: {correlation:.3f}', transform=plt.gca().transAxes, 
                verticalalignment='top', bbox=dict(boxstyle='round', facecolor='white', alpha=0.8))
        
        plt.tight_layout()
        plt.savefig(os.path.join(output_dir, 'energy_vs_hairpins.png'), dpi=300, bbox_inches='tight')
        plt.close()
    else:
        print("Warning: Energy and hairpin data length mismatch or missing data")


def plot_hairpin_complexity_heatmap(stats: Dict[str, Any], output_dir: str):
    """Generate heatmap showing hairpin complexity patterns."""
    plt.figure(figsize=(10, 8))
    
    # Get hairpin counts per sequence
    hairpin_counts = stats['hairpins']['distribution']
    if hairpin_counts:
        # Count occurrences of each hairpin count
        from collections import Counter
        hairpin_counter = Counter(hairpin_counts)
        
        # Sort by hairpin count
        sorted_counts = sorted(hairpin_counter.items())
        hairpin_values = [str(item[0]) for item in sorted_counts]
        counts = [item[1] for item in sorted_counts]
        
        # Create heatmap data
        hairpin_data = []
        hairpin_labels = []
        
        for hairpin_count, count in sorted_counts:
            hairpin_labels.append(f'{hairpin_count} Hairpins')
            hairpin_data.append([count])
        
        if hairpin_data:
            # Create heatmap
            sns.heatmap(hairpin_data, 
                       yticklabels=hairpin_labels,
                       xticklabels=['Count'],
                       annot=True, 
                       fmt='d',
                       cmap='Reds',
                       cbar_kws={'label': 'Number of Sequences'})
            
            plt.title('Hairpin Count Distribution Heatmap', fontsize=14, fontweight='bold')
            plt.xlabel('')
            plt.ylabel('Hairpin Count per Sequence')
            plt.tight_layout()
            plt.savefig(os.path.join(output_dir, 'hairpin_complexity_heatmap.png'), dpi=300, bbox_inches='tight')
            plt.close()
        else:
            print("Warning: No hairpin data found for heatmap")
    else:
        print("Warning: No hairpin data found for heatmap")


def plot_hairpins_per_sequence(stats: Dict[str, Any], output_dir: str):
    """Create a separate single plot showing hairpins per sequence distribution."""
    plt.figure(figsize=(12, 8))
    
    hairpin_counts = stats['hairpins']['distribution']
    if hairpin_counts:
        plt.hist(hairpin_counts, bins=30, color='lightcoral', alpha=0.7, edgecolor='black', linewidth=1.5)
        plt.xlabel('Number of Hairpins per Sequence', fontsize=12)
        plt.ylabel('Frequency', fontsize=12)
        plt.title('Distribution of Hairpins per Sequence', fontsize=14, fontweight='bold')
        plt.grid(True, alpha=0.3, linestyle='--')
        
        # Add statistics text
        mean_hairpins = np.mean(hairpin_counts)
        std_hairpins = np.std(hairpin_counts)
        median_hairpins = np.median(hairpin_counts)
        
        stats_text = f'Mean: {mean_hairpins:.2f} ± {std_hairpins:.2f}\nMedian: {median_hairpins:.1f}\nTotal sequences: {len(hairpin_counts)}'
        plt.text(0.98, 0.98, stats_text, transform=plt.gca().transAxes, 
                verticalalignment='top', horizontalalignment='right',
                bbox=dict(boxstyle='round', facecolor='white', alpha=0.8),
                fontsize=10)
        
        plt.tight_layout()
        plt.savefig(os.path.join(output_dir, 'hairpins_per_sequence.png'), dpi=300, bbox_inches='tight')
        plt.close()
        print("Hairpins per sequence plot saved to: hairpins_per_sequence.png")
    else:
        print("Warning: No hairpin data found for plotting")


def create_summary_figure(stats: Dict[str, Any], output_dir: str):
    """Create combined multi-panel summary figure."""
    fig = plt.figure(figsize=(28, 16))
    
    # Create a 2x4 grid (removed structural elements and max junction order)
    gs = fig.add_gridspec(2, 4, hspace=0.3, wspace=0.3)
    
    # Panel 1: Hairpin distribution
    ax1 = fig.add_subplot(gs[0, 0])
    hairpin_counts = stats['hairpins']['distribution']
    if hairpin_counts:
        from collections import Counter
        hairpin_counter = Counter(hairpin_counts)
        sorted_counts = sorted(hairpin_counter.items())
        hairpin_values = [str(item[0]) for item in sorted_counts]
        counts = [item[1] for item in sorted_counts]
        bars = ax1.bar(hairpin_values, counts, color='lightcoral', alpha=0.7)
        ax1.set_title('Hairpin Count Distribution', fontweight='bold')
        ax1.set_xlabel('Hairpins per Sequence')
        ax1.set_ylabel('Number of Sequences')
        ax1.tick_params(axis='x', rotation=45)
    
    # Panel 2: Total elements histogram
    ax2 = fig.add_subplot(gs[0, 1])
    ax2.hist(stats['total_elements']['distribution'], bins=50, color='skyblue', alpha=0.7, edgecolor='black')
    ax2.set_title('Total Elements per Sequence', fontweight='bold')
    ax2.set_xlabel('Total Elements')
    ax2.set_ylabel('Frequency')
    ax2.grid(alpha=0.3)
    
    # Panel 3: Energy histogram
    ax3 = fig.add_subplot(gs[0, 2])
    energies = stats['energies']['distribution']
    if energies:
        ax3.hist(energies, bins=30, color='purple', alpha=0.7, edgecolor='black')
        ax3.set_title('Folding Energy Distribution', fontweight='bold')
        ax3.set_xlabel('Energy (kcal/mol)')
        ax3.set_ylabel('Frequency')
        ax3.grid(alpha=0.3)
    
    # Panel 4: Energy vs Hairpins scatter plot
    ax4 = fig.add_subplot(gs[0, 3])
    energies = stats['energies']['distribution']
    hairpin_counts = stats['hairpins']['distribution']
    if energies and hairpin_counts and len(energies) == len(hairpin_counts):
        ax4.scatter(hairpin_counts, energies, alpha=0.6, color='purple', s=20)
        # Add trend line
        z = np.polyfit(hairpin_counts, energies, 1)
        p = np.poly1d(z)
        ax4.plot(sorted(set(hairpin_counts)), p(sorted(set(hairpin_counts))), "r--", alpha=0.8, linewidth=2)
        ax4.set_title('Energy vs Hairpin Count', fontweight='bold')
        ax4.set_xlabel('Hairpins per Sequence')
        ax4.set_ylabel('Energy (kcal/mol)')
        ax4.grid(alpha=0.3)
    
    # Panel 5: Hairpins histogram (expanded to show full distribution)
    ax5 = fig.add_subplot(gs[1, 0])
    ax5.hist(stats['hairpins']['distribution'], bins=30, color='lightcoral', alpha=0.7, edgecolor='black')
    ax5.set_title('Hairpins per Sequence', fontweight='bold')
    ax5.set_xlabel('Hairpins')
    ax5.set_ylabel('Frequency')
    ax5.grid(alpha=0.3)
    
    # Panel 6: Stems histogram
    ax6 = fig.add_subplot(gs[1, 1])
    ax6.hist(stats['stems']['distribution'], bins=30, color='lightgreen', alpha=0.7, edgecolor='black')
    ax6.set_title('Stems per Sequence', fontweight='bold')
    ax6.set_xlabel('Stems')
    ax6.set_ylabel('Frequency')
    ax6.grid(alpha=0.3)
    
    # Panel 7: Hairpin complexity heatmap
    ax7 = fig.add_subplot(gs[1, 2])
    if hairpin_counts:
        from collections import Counter
        hairpin_counter = Counter(hairpin_counts)
        sorted_counts = sorted(hairpin_counter.items())
        
        hairpin_data = []
        hairpin_labels = []
        for hairpin_count, count in sorted_counts:
            hairpin_labels.append(f'{hairpin_count}H')
            hairpin_data.append([count])
        
        if hairpin_data:
            sns.heatmap(hairpin_data, 
                       yticklabels=hairpin_labels,
                       xticklabels=['Count'],
                       annot=True, 
                       fmt='d',
                       cmap='Reds',
                       cbar_kws={'label': 'Count'},
                       ax=ax7)
            ax7.set_title('Hairpin Distribution Heatmap', fontweight='bold')
            ax7.set_xlabel('')
            ax7.set_ylabel('Hairpin Count')
    
    # Panel 8: Keep empty or reuse for additional visualization
    ax8 = fig.add_subplot(gs[1, 3])
    ax8.axis('off')  # Hide empty panel
    
    # Add overall title
    fig.suptitle('RNA Secondary Structure Analysis Summary', fontsize=16, fontweight='bold', y=0.98)
    
    plt.savefig(os.path.join(output_dir, 'structure_analysis_summary.png'), dpi=300, bbox_inches='tight')
    plt.close()


def analyze_positional_heterogeneity_from_sequences(sequences: List[Tuple[str, str, str, float]]) -> Dict[str, Any]:
    """
    Analyze nucleotide frequency at each position from sequences.
    
    Args:
        sequences: List of (header, sequence, dot_bracket, energy) tuples
    
    Returns:
        Dictionary with heterogeneity analysis results
    """
    if not sequences:
        return {}
    
    # Get sequence length (assuming all sequences have same length)
    seq_length = len(sequences[0][1])
    
    # Count nucleotides at each position
    position_counts = defaultdict(lambda: Counter())
    
    for header, sequence, dot_bracket, energy in sequences:
        for pos, nucleotide in enumerate(sequence):
            position_counts[pos][nucleotide] += 1
    
    # Calculate statistics
    total_sequences = len(sequences)
    heterogeneity_stats = {}
    
    for pos in range(seq_length):
        counts = position_counts[pos]
        total_count = sum(counts.values())
        
        # Calculate entropy (Shannon entropy)
        entropy = 0.0
        for count in counts.values():
            if count > 0:
                p = count / total_count
                entropy -= p * np.log2(p)
        
        # Calculate most common nucleotide and its frequency
        most_common_nt, most_common_count = counts.most_common(1)[0]
        max_frequency = most_common_count / total_count
        
        # Calculate number of different nucleotides at this position
        num_variants = len([count for count in counts.values() if count > 0])
        
        heterogeneity_stats[pos] = {
            'counts': counts,
            'entropy': entropy,
            'max_frequency': max_frequency,
            'most_common_nt': most_common_nt,
            'num_variants': num_variants,
            'total_count': total_count
        }
    
    return {
        'position_stats': heterogeneity_stats,
        'total_sequences': total_sequences,
        'sequence_length': seq_length
    }


def create_sequence_logo_from_stats(stats: Dict[str, Any], output_dir: str):
    """Create a sequence logo from stats dictionary."""
    sequences = stats.get('all_sequences', [])
    if not sequences:
        print("Warning: No sequences available for sequence logo")
        return
    
    # Analyze positional heterogeneity
    analysis_results = analyze_positional_heterogeneity_from_sequences(sequences)
    if not analysis_results:
        print("Warning: Could not analyze positional heterogeneity")
        return
    
    position_stats = analysis_results['position_stats']
    seq_length = analysis_results['sequence_length']
    
    # Set up the plot
    fig, ax = plt.subplots(figsize=(max(seq_length * 0.4, 16), 8))
    
    # Colors for nucleotides
    nt_colors = {'A': '#FF6B6B', 'C': '#4ECDC4', 'G': '#45B7D1', 'T': '#96CEB4', 'U': '#96CEB4'}
    nucleotide_order = ['A', 'C', 'G', 'T']
    
    # Calculate total height needed for each position
    y_positions = []
    max_height = 2.0
    
    for pos in range(seq_length):
        stats_pos = position_stats[pos]
        counts = stats_pos['counts']
        total_count = stats_pos['total_count']
        
        # Sort nucleotides by frequency (descending)
        sorted_nts = sorted(counts.items(), key=lambda x: x[1], reverse=True)
        
        # Calculate heights proportional to frequency
        heights = []
        cumulative_height = 0
        
        for nt, count in sorted_nts:
            frequency = count / total_count
            height = frequency * max_height
            heights.append((nt, height, cumulative_height))
            cumulative_height += height
        
        y_positions.append(heights)
    
    # Draw the sequence logo
    for pos in range(seq_length):
        heights_info = y_positions[pos]
        
        for nt, height, y_start in heights_info:
            if height > 0.01:  # Only draw if frequency > 1%
                # Color based on nucleotide type
                color = nt_colors.get(nt, '#666666')
                
                # Create rectangle for the nucleotide
                rect = patches.Rectangle((pos, y_start), 0.8, height, 
                                       facecolor=color, alpha=0.8, edgecolor='black', linewidth=0.5)
                ax.add_patch(rect)
                
                # Add nucleotide letter
                if height > 0.1:  # Only add letter if height is sufficient
                    ax.text(pos + 0.4, y_start + height/2, nt, 
                           ha='center', va='center', fontsize=max(8, height * 20), 
                           fontweight='bold', color='black')
    
    # Format the plot
    ax.set_xlim(-0.5, seq_length - 0.5)
    ax.set_ylim(0, max_height)
    ax.set_xlabel('Position')
    ax.set_ylabel('Frequency')
    ax.set_title('Sequence Logo\n(Letter size and color intensity represent nucleotide frequency)')
    ax.grid(True, alpha=0.3)
    
    # Add legend
    legend_elements = [patches.Patch(color=nt_colors[nt], label=nt) for nt in nucleotide_order]
    ax.legend(handles=legend_elements, loc='upper right')
    
    plt.tight_layout()
    plt.savefig(os.path.join(output_dir, 'sequence_logo.png'), dpi=300, bbox_inches='tight')
    plt.close()
    
    print("Sequence logo saved to: sequence_logo.png")


def create_heterogeneity_visualization_from_stats(stats: Dict[str, Any], output_dir: str):
    """Create heterogeneity visualization from stats dictionary."""
    sequences = stats.get('all_sequences', [])
    if not sequences:
        print("Warning: No sequences available for heterogeneity visualization")
        return
    
    # Analyze positional heterogeneity
    analysis_results = analyze_positional_heterogeneity_from_sequences(sequences)
    if not analysis_results:
        print("Warning: Could not analyze positional heterogeneity")
        return
    
    position_stats = analysis_results['position_stats']
    total_sequences = analysis_results['total_sequences']
    seq_length = analysis_results['sequence_length']
    
    # Set up the plot
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(max(seq_length * 0.3, 12), 10))
    
    # Colors for nucleotides
    nt_colors = {'A': '#FF6B6B', 'C': '#4ECDC4', 'G': '#45B7D1', 'T': '#96CEB4', 'U': '#96CEB4'}
    
    # Plot 1: Nucleotide frequency heatmap
    frequency_matrix = np.zeros((4, seq_length))
    nucleotide_order = ['A', 'C', 'G', 'T']
    
    for pos in range(seq_length):
        stats_pos = position_stats[pos]
        for i, nt in enumerate(nucleotide_order):
            count = stats_pos['counts'].get(nt, 0)
            frequency_matrix[i, pos] = count / total_sequences
    
    im1 = ax1.imshow(frequency_matrix, aspect='auto', cmap='viridis', interpolation='nearest')
    ax1.set_yticks(range(4))
    ax1.set_yticklabels(nucleotide_order)
    ax1.set_xlabel('Position')
    ax1.set_ylabel('Nucleotide')
    ax1.set_title('Nucleotide Frequency Heatmap')
    
    # Add colorbar
    cbar1 = plt.colorbar(im1, ax=ax1, orientation='horizontal', pad=0.1)
    cbar1.set_label('Frequency')
    
    # Plot 2: Entropy and variability
    positions = list(range(seq_length))
    entropies = [position_stats[pos]['entropy'] for pos in positions]
    max_frequencies = [position_stats[pos]['max_frequency'] for pos in positions]
    num_variants = [position_stats[pos]['num_variants'] for pos in positions]
    
    # Create dual y-axis plot
    ax2_twin = ax2.twinx()
    
    # Plot entropy
    line1 = ax2.plot(positions, entropies, 'b-', linewidth=2, label='Entropy', alpha=0.7)
    ax2.set_xlabel('Position')
    ax2.set_ylabel('Entropy (bits)', color='b')
    ax2.tick_params(axis='y', labelcolor='b')
    
    # Plot max frequency
    line2 = ax2_twin.plot(positions, max_frequencies, 'r-', linewidth=2, label='Max Frequency', alpha=0.7)
    ax2_twin.set_ylabel('Maximum Frequency', color='r')
    ax2_twin.tick_params(axis='y', labelcolor='r')
    
    # Add bars for number of variants
    bars = ax2.bar(positions, [e * 0.5 for e in entropies], alpha=0.3, color='gray', label='Entropy (scaled)')
    
    ax2.set_title('Positional Variability Metrics')
    ax2.grid(True, alpha=0.3)
    
    # Add legend
    lines = line1 + line2
    labels = [l.get_label() for l in lines]
    ax2.legend(lines, labels, loc='upper right')
    
    plt.tight_layout()
    plt.savefig(os.path.join(output_dir, 'heterogeneity_analysis.png'), dpi=300, bbox_inches='tight')
    plt.close()
    
    print("Heterogeneity analysis saved to: heterogeneity_analysis.png")


def print_statistics_summary(stats: Dict[str, Any]):
    """Print summary statistics to console."""
    print("\n" + "="*60)
    print("RNA STRUCTURE ANALYSIS SUMMARY")
    print("="*60)
    
    print(f"Total sequences analyzed: {stats['total_sequences']:,}")
    print(f"Successfully parsed: {stats['valid_structures']:,} ({stats['success_rate']:.1%})")
    print(f"Failed to parse: {stats['failed_structures']:,}")
    
    print(f"\nSTRUCTURAL ELEMENTS:")
    print(f"  Hairpins: {stats['hairpins']['total']:,} (mean: {stats['hairpins']['mean']:.2f} ± {stats['hairpins']['std']:.2f})")
    print(f"    - Stable: {stats['hairpins']['total_stable']:,} (≥4 bp stems)")
    print(f"    - Unstable: {stats['hairpins']['total_unstable']:,} (<4 bp stems)")
    print(f"  Interior loops: {stats['interior_loops']['total']:,} (mean: {stats['interior_loops']['mean']:.2f} ± {stats['interior_loops']['std']:.2f})")
    print(f"  Bulges: {stats['bulges']['total']:,} (mean: {stats['bulges']['mean']:.2f} ± {stats['bulges']['std']:.2f})")
    print(f"  Stems: {stats['stems']['total']:,} (mean: {stats['stems']['mean']:.2f} ± {stats['stems']['std']:.2f})")
    print(f"    - Stable: {stats['stems']['total_stable']:,} (≥3 bp)")
    print(f"    - Unstable: {stats['stems']['total_unstable']:,} (<3 bp)")
    
    print(f"\nJUNCTION TYPES:")
    for junction_type in sorted(stats['junctions'].keys(), key=lambda x: int(x[:-1]) if x[:-1].isdigit() else 0):
        count = stats['junctions'][junction_type]
        print(f"  {junction_type}: {count:,}")
    
    print(f"\nHAIRPIN DISTRIBUTION:")
    from collections import Counter
    hairpin_counter = Counter(stats['hairpins']['distribution'])
    for hairpin_count in sorted(hairpin_counter.keys()):
        count = hairpin_counter[hairpin_count]
        percentage = (count / stats['valid_structures']) * 100 if stats['valid_structures'] > 0 else 0
        print(f"  {hairpin_count} hairpins: {count:,} sequences ({percentage:.1f}%)")
    
    print(f"\nENERGY STATISTICS:")
    print(f"  Mean energy: {stats['energies']['mean']:.2f} ± {stats['energies']['std']:.2f} kcal/mol")
    print(f"  Energy range: {stats['energies']['min']:.2f} to {stats['energies']['max']:.2f} kcal/mol")
    
    print(f"\nCOMPLEXITY METRICS:")
    print(f"  Total elements per sequence: {stats['total_elements']['mean']:.2f} ± {stats['total_elements']['std']:.2f}")
    print(f"  Max junction order per sequence: {stats['max_junction_orders']['mean']:.2f} ± {stats['max_junction_orders']['std']:.2f}")
    
    print("="*60)


def main():
    """Main function with CLI interface."""
    parser = argparse.ArgumentParser(
        description="Analyze RNA secondary structures from FASTA files with dot-bracket notation",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  python analyze_rna_structure.py input.fasta
  python analyze_rna_structure.py input.fasta --output-dir results/
  python analyze_rna_structure.py input.fasta --max-seq 1000 --sampling random
  python analyze_rna_structure.py input.fasta --max-seq 500 --sampling top
        """
    )
    
    parser.add_argument('fasta_file', help='Input FASTA file with RNA structures')
    parser.add_argument('--output-dir', '-o', default='structure_analysis', 
                       help='Output directory for plots (default: structure_analysis)')
    parser.add_argument('--max-seq', type=int, default=None,
                       help='Maximum number of sequences to analyze (default: all)')
    parser.add_argument('--sampling', choices=['random', 'top'], default='random',
                       help='Sampling method when max-seq is specified: random or top (default: random)')
    parser.add_argument('--seed', type=int, default=42,
                       help='Random seed for reproducible sampling (default: 42)')
    parser.add_argument('--export-hairpins', type=str, 
                       help='Export sequences with specific hairpin counts to FASTA file (e.g., "4H", "4H,5H,6H", "3H-6H")')
    parser.add_argument('--include-unstable', action='store_true',
                       help='Include unstable sequences in hairpin export (default: export only stable sequences)')
    parser.add_argument('--dna-structures', action='store_true',
                       help='Indicate that input structures were folded using DNA parameters (for consistency tracking)')
    
    args = parser.parse_args()
    
    # Check if input file exists
    if not os.path.exists(args.fasta_file):
        print(f"Error: Input file '{args.fasta_file}' not found.")
        sys.exit(1)
    
    # Create output directory
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    
    print(f"Analyzing RNA structures from: {args.fasta_file}")
    print(f"Output directory: {output_dir}")
    if args.dna_structures:
        print("Note: Input structures were folded using DNA parameters")
    
    try:
        # Parse FASTA file
        print("Parsing FASTA file...")
        sequences = parse_fasta(args.fasta_file, args.max_seq, args.sampling, args.seed)
        print(f"Found {len(sequences):,} sequences")
        
        if args.max_seq and len(sequences) == args.max_seq:
            print(f"Sampled {args.max_seq:,} sequences using '{args.sampling}' method")
        
        if not sequences:
            print("Error: No sequences found in FASTA file.")
            sys.exit(1)
        
        # Analyze structures
        stats = collect_statistics(sequences)
        
        # Generate plots
        print("Generating visualizations...")
        plot_hairpin_distribution(stats, str(output_dir))
        plot_hairpins_per_sequence(stats, str(output_dir))  # New standalone plot
        plot_energy_histogram(stats, str(output_dir))
        plot_energy_vs_hairpins(stats, str(output_dir))
        plot_hairpin_complexity_heatmap(stats, str(output_dir))
        create_summary_figure(stats, str(output_dir))
        
        # Generate structure example visualizations
        try:
            plot_structure_examples(stats, str(output_dir))
        except Exception as e:
            print(f"Warning: Error generating structure examples: {e}")
            import traceback
            traceback.print_exc()
            print("Continuing with other analyses...")
        
        # Generate sequence logo visualization
        try:
            create_sequence_logo_from_stats(stats, str(output_dir))
        except Exception as e:
            print(f"Warning: Error generating sequence logo: {e}")
            import traceback
            traceback.print_exc()
            print("Continuing with other analyses...")
        
        # Generate heterogeneity visualization
        try:
            create_heterogeneity_visualization_from_stats(stats, str(output_dir))
        except Exception as e:
            print(f"Warning: Error generating heterogeneity visualization: {e}")
            import traceback
            traceback.print_exc()
            print("Continuing with other analyses...")
        
        # Save element sequences
        try:
            save_element_sequences(stats, str(output_dir))
        except Exception as e:
            print(f"Warning: Error saving element sequences: {e}")
        
        # Export hairpin sequences if requested
        if args.export_hairpins:
            print(f"\nExporting sequences with hairpin counts: {args.export_hairpins}")
            hairpin_counts = parse_hairpin_export_spec(args.export_hairpins)
            if hairpin_counts:
                export_hairpin_sequences(stats, hairpin_counts, str(output_dir), args.include_unstable)
            else:
                print("No valid hairpin counts specified for export")
        
        # Print summary
        print_statistics_summary(stats)
        
        print(f"\nAnalysis complete! Plots saved to: {output_dir}")
        
    except Exception as e:
        print(f"Error during analysis: {e}")
        import traceback
        traceback.print_exc()
        sys.exit(1)


if __name__ == "__main__":
    main()
