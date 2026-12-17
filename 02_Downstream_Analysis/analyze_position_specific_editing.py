#!/usr/bin/env python3
# Calculate editing independently at each target and plot the results.
# Requires Python 3, pysam, pandas, NumPy, openpyxl, matplotlib, seaborn.
# Input: Indexed *.filtered.bam files
# Output via step 07: results/editing_single_base TSV, Excel, PDF and PNG files
# Targets: 238, 241, 242, 243 and 244 (1-based). Per-site Q30 calls at MAPQ 30 or higher.
# -*- coding: utf-8 -*-
"""
Analyze position-specific base editing patterns at 5 positions (238, 241-244)
Supports individual replicates and merged results by condition
"""

import pysam
import sys
import os
from collections import defaultdict, Counter
import argparse
from pathlib import Path
import re
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns

EXCLUDE_DIRS = {'logs', 'stats', 'summary', 'results'}

def analyze_position_bases(bam_file, ref_name, positions, min_mapq=30, min_base_qual=30):
    """
    Analyze base distribution at each position
    
    Returns:
        dict: {position: Counter({'A': count, 'C': count, 'G': count, 'T': count, 'N': count})}
        dict: {position: total_count}
    """
    bam = pysam.AlignmentFile(bam_file, "rb")
    
    # Initialize counters for each position
    position_bases = {pos: Counter() for pos in positions}
    # Each site has its own denominator. A missing call elsewhere does not remove this base.
    position_totals = {pos: 0 for pos in positions}
    
    start = min(positions) - 1
    end = max(positions)
    
    for read in bam.fetch(ref_name, start, end):
        # Skip low quality reads
        if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_qcfail:
            continue
        
        if read.mapping_quality < min_mapq:
            continue
        
        # Get aligned pairs
        aligned_pairs = read.get_aligned_pairs(matches_only=False)
        
        for read_pos, ref_pos in aligned_pairs:
            # Convert to 1-based position
            if ref_pos is not None:
                ref_pos_1based = ref_pos + 1
                
                if ref_pos_1based in positions:
                    if read_pos is not None:
                        base = read.query_sequence[read_pos]
                        qual = read.query_qualities[read_pos]
                        
                        # Apply base quality filter
                        if qual >= min_base_qual:
                            position_bases[ref_pos_1based][base] += 1
                            position_totals[ref_pos_1based] += 1
    
    bam.close()
    
    return position_bases, position_totals

def extract_condition_from_filename(filename):
    """Extract condition from filename"""
    basename = os.path.basename(filename)
    
    if 'blast' in basename.lower():
        return 'blasts'
    elif 'tube' in basename.lower():
        return 'tubes'
    elif 'MOI' in basename or 'moi' in basename:
        match = re.search(r'MOI[_-](\d+)', basename, re.IGNORECASE)
        if match:
            return f'MOI_{match.group(1)}'
    elif 'cl' in basename.lower():
        match = re.search(r'cl(\d+)', basename, re.IGNORECASE)
        if match:
            return f'clone_{match.group(1)}'
    
    return 'unknown'

def find_bam_files(input_path, pattern='*.filtered.bam'):
    """Find BAM files, grouping by condition"""
    path = Path(input_path)
    
    if path.is_file():
        # Single BAM file
        replicate_name = path.stem.replace('.filtered', '').replace('.sorted', '')
        condition = extract_condition_from_filename(str(path))
        return {condition: {replicate_name: str(path)}}
    
    elif path.is_dir():
        # Directory with BAM files - group by condition
        bam_by_condition = defaultdict(dict)
        
        for bam_file in sorted(path.glob(pattern)):
            # Check if in excluded directory
            is_excluded = False
            for parent in bam_file.parents:
                if parent.name in EXCLUDE_DIRS:
                    is_excluded = True
                    break
            
            if not is_excluded:
                condition = extract_condition_from_filename(str(bam_file))
                replicate_name = bam_file.stem.replace('.filtered', '').replace('.sorted', '')
                bam_by_condition[condition][replicate_name] = str(bam_file)
        
        return dict(bam_by_condition)
    else:
        raise ValueError(f"Input path not found: {input_path}")

def merge_position_data(position_bases_list):
    """Merge position data from multiple replicates"""
    merged = {}
    
    if not position_bases_list:
        return merged
    
    # Get all positions
    positions = position_bases_list[0][0].keys()
    
    for pos in positions:
        merged[pos] = Counter()
        for position_bases, _ in position_bases_list:
            merged[pos].update(position_bases[pos])
    
    # Calculate totals
    merged_totals = {pos: sum(merged[pos].values()) for pos in positions}
    
    return merged, merged_totals

def create_position_summary(position_bases, position_totals, sample_name, replicate_name=None):
    """Create a summary DataFrame for a single sample or replicate"""
    
    bases = ['A', 'C', 'G', 'T', 'N']
    data = []
    
    for pos in sorted(position_bases.keys()):
        total = position_totals[pos]
        
        row = {
            'Condition': sample_name,
            'Replicate': replicate_name if replicate_name else 'Merged',
            'Position': pos
        }
        
        for base in bases:
            count = position_bases[pos].get(base, 0)
            pct = (count / total * 100) if total > 0 else 0
            row[f'{base}_count'] = count
            row[f'{base}_pct'] = pct
        
        row['Total'] = total
        
        # Calculate A->G editing efficiency
        g_count = position_bases[pos].get('G', 0)
        a_count = position_bases[pos].get('A', 0)
        ag_editing = (g_count / total * 100) if total > 0 else 0
        row['A_to_G_editing_pct'] = ag_editing
        
        data.append(row)
    
    return pd.DataFrame(data)

def analyze_from_directory(input_path, ref_name, positions, min_mapq, min_base_qual):
    """
    Analyze all BAM files from a directory
    Returns both individual and merged results
    """
    # Find and group BAM files
    bam_by_condition = find_bam_files(input_path)
    
    print(f"\nFound {len(bam_by_condition)} condition(s):")
    for condition, replicates in bam_by_condition.items():
        print(f"  - {condition}: {len(replicates)} replicate(s)")
    
    all_individual_results = []
    all_merged_results = []
    
    for condition in sorted(bam_by_condition.keys()):
        replicates = bam_by_condition[condition]
        
        print(f"\n{'='*60}")
        print(f"Analyzing condition: {condition}")
        print(f"{'='*60}")
        
        condition_data = []
        
        # Analyze each replicate
        for replicate_name, bam_file in sorted(replicates.items()):
            print(f"  Processing: {replicate_name}")
            print(f"    File: {os.path.basename(bam_file)}")
            
            position_bases, position_totals = analyze_position_bases(
                bam_file, ref_name, positions, min_mapq, min_base_qual
            )
            
            condition_data.append((position_bases, position_totals))
            
            # Create individual replicate summary
            df_individual = create_position_summary(
                position_bases, position_totals, condition, replicate_name
            )
            all_individual_results.append(df_individual)
            
            # Print summary
            for pos in positions:
                total = position_totals[pos]
                g_pct = (position_bases[pos].get('G', 0) / total * 100) if total > 0 else 0
                a_pct = (position_bases[pos].get('A', 0) / total * 100) if total > 0 else 0
                print(f"      Position {pos}: {total} reads, A={a_pct:.2f}%, G={g_pct:.2f}%")
        
        # Merge replicates for this condition
        print(f"\n  Merging {len(replicates)} replicate(s) for {condition}...")
        merged_bases, merged_totals = merge_position_data(condition_data)
        
        df_merged = create_position_summary(merged_bases, merged_totals, condition, None)
        all_merged_results.append(df_merged)
        
        print(f"  Merged results for {condition}:")
        for pos in positions:
            total = merged_totals[pos]
            g_pct = (merged_bases[pos].get('G', 0) / total * 100) if total > 0 else 0
            a_pct = (merged_bases[pos].get('A', 0) / total * 100) if total > 0 else 0
            print(f"    Position {pos}: {total} reads, A={a_pct:.2f}%, G={g_pct:.2f}%")
    
    # Combine all results
    df_individual = pd.concat(all_individual_results, ignore_index=True) if all_individual_results else pd.DataFrame()
    df_merged = pd.concat(all_merged_results, ignore_index=True) if all_merged_results else pd.DataFrame()
    
    return df_individual, df_merged

def save_dataframe(df, output_file, float_format='%.2f'):
    """Save DataFrame in TSV format"""
    df.to_csv(output_file, sep='\t', index=False, float_format=float_format)
    print(f"  Saved: {output_file}")

def create_comprehensive_excel(df_individual, df_merged, output_file, positions):
    """Create a comprehensive Excel file with multiple sheets"""
    
    try:
        with pd.ExcelWriter(output_file, engine='openpyxl') as writer:
            # Sheet 1: Individual replicates - all data
            if not df_individual.empty:
                df_individual.to_excel(writer, sheet_name='Individual_All', index=False)
            
            # Sheet 2: Merged conditions - all data
            if not df_merged.empty:
                df_merged.to_excel(writer, sheet_name='Merged_All', index=False)
            
            # Sheet 3-7: Individual replicates by position
            if not df_individual.empty:
                for pos in positions:
                    pos_df = df_individual[df_individual['Position'] == pos].copy()
                    cols = ['Condition', 'Replicate', 'A_count', 'A_pct', 'C_count', 'C_pct',
                           'G_count', 'G_pct', 'T_count', 'T_pct', 'Total', 'A_to_G_editing_pct']
                    pos_df[cols].to_excel(writer, sheet_name=f'Indiv_Pos{pos}', index=False)
            
            # Sheet 8-12: Merged by position
            if not df_merged.empty:
                for pos in positions:
                    pos_df = df_merged[df_merged['Position'] == pos].copy()
                    cols = ['Condition', 'A_count', 'A_pct', 'C_count', 'C_pct',
                           'G_count', 'G_pct', 'T_count', 'T_pct', 'Total', 'A_to_G_editing_pct']
                    pos_df[cols].to_excel(writer, sheet_name=f'Merged_Pos{pos}', index=False)
            
            # Sheet 13: Summary comparison (merged only)
            if not df_merged.empty:
                summary_data = []
                for condition in df_merged['Condition'].unique():
                    cond_df = df_merged[df_merged['Condition'] == condition]
                    summary_row = {
                        'Condition': condition,
                        'Mean_A->G_editing': cond_df['A_to_G_editing_pct'].mean(),
                        'Min_A->G_editing': cond_df['A_to_G_editing_pct'].min(),
                        'Max_A->G_editing': cond_df['A_to_G_editing_pct'].max(),
                        'Mean_G_pct': cond_df['G_pct'].mean(),
                        'Mean_A_pct': cond_df['A_pct'].mean()
                    }
                    
                    # Add per-position editing
                    for pos in positions:
                        pos_val = cond_df[cond_df['Position'] == pos]['A_to_G_editing_pct'].values
                        if len(pos_val) > 0:
                            summary_row[f'Pos{pos}_editing'] = pos_val[0]
                    
                    summary_data.append(summary_row)
                
                summary_df = pd.DataFrame(summary_data)
                summary_df.to_excel(writer, sheet_name='Summary', index=False)
            
            # Sheet 14: Comparison matrix (if multiple conditions)
            if not df_merged.empty and len(df_merged['Condition'].unique()) > 1:
                conditions = sorted(df_merged['Condition'].unique())
                comparison_data = []
                
                for pos in positions:
                    row = {'Position': pos}
                    for condition in conditions:
                        val = df_merged[(df_merged['Condition'] == condition) & 
                                       (df_merged['Position'] == pos)]['A_to_G_editing_pct'].values
                        if len(val) > 0:
                            row[condition] = f"{val[0]:.2f}%"
                    comparison_data.append(row)
                
                comparison_df = pd.DataFrame(comparison_data)
                comparison_df.to_excel(writer, sheet_name='Comparison_Matrix', index=False)
            
            # Auto-adjust column widths for all sheets
            for sheet_name in writer.sheets:
                worksheet = writer.sheets[sheet_name]
                for column in worksheet.columns:
                    max_length = 0
                    column_letter = column[0].column_letter
                    for cell in column:
                        try:
                            if cell.value:
                                max_length = max(max_length, len(str(cell.value)))
                        except:
                            pass
                    adjusted_width = min(max_length + 2, 50)
                    worksheet.column_dimensions[column_letter].width = adjusted_width
        
        print(f"\nSaved comprehensive Excel: {output_file}")
        print(f"  Contains {len(pd.ExcelFile(output_file).sheet_names)} sheets")
        
    except ImportError:
        print("\nWarning: Excel output skipped (install openpyxl with: pip install openpyxl)")
    except Exception as e:
        print(f"\nWarning: Excel output failed: {e}")

def plot_editing_comparison(df_merged, output_prefix, positions):
    """Create comparison plot for merged data"""
    
    if df_merged.empty:
        return
    
    conditions = sorted(df_merged['Condition'].unique())
    
    # Line plot
    fig, ax = plt.subplots(figsize=(10, 6))
    
    for condition in conditions:
        cond_df = df_merged[df_merged['Condition'] == condition]
        values = [cond_df[cond_df['Position'] == pos]['A_to_G_editing_pct'].values[0] 
                 for pos in positions]
        
        ax.plot(positions, values, marker='o', linewidth=2.5, markersize=10, 
               label=condition, alpha=0.8)
    
    ax.set_xlabel('Position', fontsize=14, fontweight='bold')
    ax.set_ylabel('A-to-G Editing Efficiency (%)', fontsize=14, fontweight='bold')
    ax.set_title('Position-Specific Editing Efficiency (Merged Data)', 
                fontsize=16, fontweight='bold')
    ax.set_xticks(positions)
    ax.set_ylim(0, 100)
    ax.legend(fontsize=12, frameon=True, shadow=True)
    ax.grid(True, alpha=0.3, linestyle='--')
    
    plt.tight_layout()
    plt.savefig(f"{output_prefix}_merged_line_plot.png", dpi=300, bbox_inches='tight')
    plt.savefig(f"{output_prefix}_merged_line_plot.pdf", bbox_inches='tight')
    print(f"  Saved: {output_prefix}_merged_line_plot.png/pdf")
    plt.close()
    
    # Heatmap
    if len(conditions) > 1:
        fig, ax = plt.subplots(figsize=(8, max(4, len(conditions) * 0.7)))
        
        matrix = np.zeros((len(conditions), len(positions)))
        for i, condition in enumerate(conditions):
            for j, pos in enumerate(positions):
                val = df_merged[(df_merged['Condition'] == condition) & 
                               (df_merged['Position'] == pos)]['A_to_G_editing_pct'].values
                if len(val) > 0:
                    matrix[i, j] = val[0]
        
        sns.heatmap(matrix,
                   xticklabels=[f'Pos {p}' for p in positions],
                   yticklabels=conditions,
                   annot=True,
                   fmt='.1f',
                   cmap='RdYlGn',
                   vmin=0,
                   vmax=100,
                   cbar_kws={'label': 'A-to-G Editing (%)'},
                   ax=ax,
                   linewidths=1,
                   linecolor='gray')
        
        ax.set_xlabel('Position', fontsize=12, fontweight='bold')
        ax.set_ylabel('Condition', fontsize=12, fontweight='bold')
        ax.set_title('Editing Efficiency Heatmap (Merged Data)', 
                    fontsize=14, fontweight='bold')
        
        plt.tight_layout()
        plt.savefig(f"{output_prefix}_merged_heatmap.png", dpi=300, bbox_inches='tight')
        plt.savefig(f"{output_prefix}_merged_heatmap.pdf", bbox_inches='tight')
        print(f"  Saved: {output_prefix}_merged_heatmap.png/pdf")
        plt.close()

def plot_individual_comparison(df_individual, output_prefix, positions):
    """Create comparison plot showing individual replicates"""
    
    if df_individual.empty:
        return
    
    conditions = sorted(df_individual['Condition'].unique())
    
    fig, ax = plt.subplots(figsize=(12, 6))
    
    markers = ['o', 's', '^', 'D', 'v', '<', '>', 'p', '*', 'h']
    
    for i, condition in enumerate(conditions):
        cond_df = df_individual[df_individual['Condition'] == condition]
        replicates = sorted(cond_df['Replicate'].unique())
        
        for j, replicate in enumerate(replicates):
            rep_df = cond_df[cond_df['Replicate'] == replicate]
            values = [rep_df[rep_df['Position'] == pos]['A_to_G_editing_pct'].values[0] 
                     for pos in positions]
            
            marker = markers[j % len(markers)]
            label = f"{condition} - {replicate}"
            
            ax.plot(positions, values, marker=marker, linewidth=1.5, markersize=8,
                   label=label, alpha=0.7)
    
    ax.set_xlabel('Position', fontsize=14, fontweight='bold')
    ax.set_ylabel('A-to-G Editing Efficiency (%)', fontsize=14, fontweight='bold')
    ax.set_title('Position-Specific Editing - Individual Replicates', 
                fontsize=16, fontweight='bold')
    ax.set_xticks(positions)
    ax.set_ylim(0, 100)
    ax.legend(fontsize=9, frameon=True, shadow=True, ncol=2)
    ax.grid(True, alpha=0.3, linestyle='--')
    
    plt.tight_layout()
    plt.savefig(f"{output_prefix}_individual_line_plot.png", dpi=300, bbox_inches='tight')
    plt.savefig(f"{output_prefix}_individual_line_plot.pdf", bbox_inches='tight')
    print(f"  Saved: {output_prefix}_individual_line_plot.png/pdf")
    plt.close()

def main():
    parser = argparse.ArgumentParser(
        description='Analyze position-specific base editing at 5 positions (238, 241-244)',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Example usage:
  # Analyze directory with automatic condition detection
  python analyze_position_specific_editing.py \\
      --input ../07_alignment_merged_filter/sample_example/ \\
      --output ../08_editing_analysis/sample_example_single_base
  
  # Analyze multiple BAM files manually
  python analyze_position_specific_editing.py \\
      --bam rep1.bam rep2.bam rep3.bam \\
      --sample rep1 rep2 rep3 \\
      --condition sample1 \\
      --output results/sample1_single_base

Output:
  - TSV files: individual replicates and merged data
  - Excel file: comprehensive workbook with multiple sheets
  - Plots: line plots and heatmaps (PNG and PDF)
        """
    )
    
    # Input options
    input_group = parser.add_mutually_exclusive_group(required=True)
    input_group.add_argument('--input',
                            help='Input directory containing BAM files (auto-detects conditions)')
    input_group.add_argument('--bam', nargs='+',
                            help='Input BAM file(s) for manual specification')
    
    parser.add_argument('--sample', nargs='+',
                       help='Sample/replicate name(s) (required with --bam)')
    parser.add_argument('--condition',
                       help='Condition name (optional, for manual specification)')
    parser.add_argument('--ref', default='DUX4_PAS_Unedited',
                       help='Reference name (default: DUX4_PAS_Unedited)')
    parser.add_argument('--positions', default='238,241,242,243,244',
                       help='Positions to analyze (1-based, comma-separated, default: 238,241,242,243,244)')
    parser.add_argument('--min-mapq', type=int, default=30,
                       help='Minimum MAPQ (default: 30)')
    parser.add_argument('--min-base-quality', type=int, default=30,
                       help='Minimum base quality (default: 30)')
    parser.add_argument('--output', required=True,
                       help='Output prefix for all result files')
    parser.add_argument('--pattern', default='*.filtered.bam',
                       help='BAM file pattern for directory mode (default: *.filtered.bam)')
    
    args = parser.parse_args()
    
    # Parse positions
    positions = [int(p) for p in args.positions.split(',')]
    
    print(f"\n{'='*60}")
    print(f"Single Base Editing Efficiency Analysis")
    print(f"{'='*60}")
    print(f"Positions: {positions}")
    print(f"Min MAPQ: {args.min_mapq}")
    print(f"Min base quality: {args.min_base_quality}")
    
    # Create output directory
    output_dir = os.path.dirname(args.output)
    if output_dir and not os.path.exists(output_dir):
        os.makedirs(output_dir)
    
    # Analyze samples
    if args.input:
        # Directory mode - auto-detect conditions
        print(f"Input directory: {args.input}")
        df_individual, df_merged = analyze_from_directory(
            args.input, args.ref, positions, args.min_mapq, args.min_base_quality
        )
    else:
        # Manual mode
        if not args.sample or len(args.bam) != len(args.sample):
            print("Error: With --bam, must provide --sample with matching number of names")
            sys.exit(1)
        
        condition = args.condition if args.condition else 'sample'
        print(f"Condition: {condition}")
        print(f"Replicates: {', '.join(args.sample)}")
        
        individual_results = []
        condition_data = []
        
        for bam_file, sample_name in zip(args.bam, args.sample):
            print(f"\nAnalyzing: {sample_name}")
            print(f"  File: {os.path.basename(bam_file)}")
            
            position_bases, position_totals = analyze_position_bases(
                bam_file, args.ref, positions, args.min_mapq, args.min_base_quality
            )
            
            condition_data.append((position_bases, position_totals))
            
            df = create_position_summary(position_bases, position_totals, condition, sample_name)
            individual_results.append(df)
            
            for pos in positions:
                total = position_totals[pos]
                g_pct = (position_bases[pos].get('G', 0) / total * 100) if total > 0 else 0
                print(f"    Position {pos}: {total} reads, {g_pct:.2f}% G")
        
        # Merge
        print(f"\nMerging {len(args.sample)} replicate(s)...")
        merged_bases, merged_totals = merge_position_data(condition_data)
        df_merged_single = create_position_summary(merged_bases, merged_totals, condition, None)
        
        df_individual = pd.concat(individual_results, ignore_index=True)
        df_merged = df_merged_single
    
    # Save results
    print(f"\n{'='*60}")
    print("Saving results...")
    print(f"{'='*60}")
    
    # TSV files
    if not df_individual.empty:
        save_dataframe(df_individual, f"{args.output}_individual.tsv")
    
    if not df_merged.empty:
        save_dataframe(df_merged, f"{args.output}_merged.tsv")
    
    # Excel file
    create_comprehensive_excel(df_individual, df_merged, f"{args.output}_comprehensive.xlsx", positions)
    
    # Plots
    print(f"\n{'='*60}")
    print("Generating plots...")
    print(f"{'='*60}")
    
    if not df_merged.empty:
        plot_editing_comparison(df_merged, args.output, positions)
    
    if not df_individual.empty:
        plot_individual_comparison(df_individual, args.output, positions)
    
    print(f"\n{'='*60}")
    print("Analysis complete!")
    print(f"{'='*60}")
    print("\nGenerated files:")
    print(f"  - {args.output}_individual.tsv (individual replicates)")
    print(f"  - {args.output}_merged.tsv (merged by condition)")
    print(f"  - {args.output}_comprehensive.xlsx (Excel with multiple sheets)")
    print(f"  - {args.output}_*.png/pdf (plots)")
    print(f"\n")

if __name__ == '__main__':
    main()