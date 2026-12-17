#!/usr/bin/env python3
# Count A and G across complete reads in each library.
# Requires Python 3, pysam, pandas, openpyxl.
# Input: Indexed *.filtered.bam files
# Output via step 09: results/editing_effi_base_reads_level private workbooks
# Targets: 238, 241, 242, 243 and 244 (1-based). MAPQ and base quality at least 30. Read and base denominators differ.
# -*- coding: utf-8 -*-
"""
Count A and G bases at specific positions for each read
Calculate both base-level and read-level editing efficiency
"""

import pysam
import sys
import os
import argparse
import pandas as pd
from collections import defaultdict

try:
    from openpyxl import Workbook
    from openpyxl.styles import Font, Alignment, PatternFill
    from openpyxl.utils.dataframe import dataframe_to_rows
    EXCEL_AVAILABLE = True
except ImportError:
    EXCEL_AVAILABLE = False
    print("Warning: openpyxl not available. Install with: pip install openpyxl")

def get_base_at_position(read, ref_pos, min_base_qual=30):
    """Extract base at a specific reference position from a read"""
    try:
        aligned_pairs = read.get_aligned_pairs(matches_only=False)
        
        for read_pos, ref_pos_in_pair in aligned_pairs:
            if ref_pos_in_pair == ref_pos:
                if read_pos is not None:
                    base = read.query_sequence[read_pos]
                    qual = read.query_qualities[read_pos]
                    if qual >= min_base_qual:
                        return base
                return None
        return None
    except:
        return None

def count_bases_per_read(bam_file, ref_name, positions, min_mapq=30, min_base_qual=30):
    """
    Count A and G bases at specified positions for each read
    
    Returns:
        read_data: list of dicts with read_name, A_count, G_count, pattern, edited_status
        summary: dict with overall statistics
    """
    bam = pysam.AlignmentFile(bam_file, "rb")
    
    read_data = []
    total_reads = 0
    reads_with_all_positions = 0
    skipped_reads = 0
    
    # Base-level counts
    total_a_count = 0
    total_g_count = 0
    total_other_count = 0
    
    # Read-level counts
    unedited_reads = 0  # All A (AAAAA)
    edited_reads = 0    # At least 1 G
    
    start = min(positions) - 1
    end = max(positions)
    
    print(f"\nProcessing BAM file: {os.path.basename(bam_file)}")
    print(f"Reference: {ref_name}")
    print(f"Positions: {positions}")
    print(f"Min MAPQ: {min_mapq}, Min base quality: {min_base_qual}")
    print(f"\nAnalyzing reads...")
    
    for read in bam.fetch(ref_name, start, end):
        total_reads += 1
        
        # Skip unwanted reads
        if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_qcfail:
            skipped_reads += 1
            continue
        
        if read.mapping_quality < min_mapq:
            skipped_reads += 1
            continue
        
        # Get bases at each position
        bases = []
        all_positions_covered = True
        
        for pos in positions:
            base = get_base_at_position(read, pos - 1, min_base_qual)
            if base is None:
                all_positions_covered = False
                break
            bases.append(base)
        
        if not all_positions_covered:
            skipped_reads += 1
            continue
        
        # Count A and G for this read
        a_count = bases.count('A')
        g_count = bases.count('G')
        other_count = len(bases) - a_count - g_count
        pattern = ''.join(bases)
        
        # Determine editing status (read-level)
        # All-A is stricter than no G when another base occurs.
        if g_count == 0:
            # Unedited: all positions are A (or other bases, but no G)
            edited_status = 'Unedited'
            if a_count == len(positions):  # Strictly all A
                unedited_reads += 1
        else:
            # Edited: at least one G
            edited_status = 'Edited'
            edited_reads += 1
        
        # Store read data
        read_data.append({
            'Read_Name': read.query_name,
            'A_Count': a_count,
            'G_Count': g_count,
            'Other_Count': other_count,
            'Pattern': pattern,
            'Editing_Status': edited_status,
            'Total_Positions': len(positions)
        })
        
        # Update base-level totals
        total_a_count += a_count
        total_g_count += g_count
        total_other_count += other_count
        reads_with_all_positions += 1
        
        # Progress indicator
        if reads_with_all_positions % 10000 == 0:
            print(f"  Processed {reads_with_all_positions:,} reads...")
    
    bam.close()
    
    # Counts can be zero. A percentage without a denominator is unavailable.
    total_bases_checked = reads_with_all_positions * len(positions)
    
    # Read-level editing efficiency
    read_level_efficiency = (edited_reads / reads_with_all_positions * 100) if reads_with_all_positions > 0 else None
    
    # Base-level editing efficiency
    base_level_efficiency = (total_g_count / (total_a_count + total_g_count) * 100) if (total_a_count + total_g_count) > 0 else None
    
    summary = {
        # Read counts
        'Total_Reads_In_Region': total_reads,
        'Reads_Analyzed': reads_with_all_positions,
        'Reads_Skipped': skipped_reads,
        
        # Read-level editing
        'Unedited_Reads': unedited_reads,
        'Edited_Reads': edited_reads,
        'Read_Level_Editing_Efficiency': read_level_efficiency,
        
        # Base-level counts
        'Total_Positions_Checked': len(positions),
        'Total_Bases_Checked': total_bases_checked,
        'Total_A_Count': total_a_count,
        'Total_G_Count': total_g_count,
        'Total_Other_Count': total_other_count,
        # With no analysed reads these shares have no denominator and are reported as Unavailable.
        'Percent_A': (total_a_count / total_bases_checked * 100) if total_bases_checked > 0 else None,
        'Percent_G': (total_g_count / total_bases_checked * 100) if total_bases_checked > 0 else None,
        'Percent_Other': (total_other_count / total_bases_checked * 100) if total_bases_checked > 0 else None,
        'Base_Level_Editing_Efficiency': base_level_efficiency
    }
    
    print(f"\nDone! Analyzed {reads_with_all_positions:,} reads")
    
    return read_data, summary

def percent_text(value):
    return "Unavailable" if value is None else f"{value:.2f}%"


def save_to_excel(read_data, summary, output_file, positions):
    """Save results to Excel file with three sheets"""
    
    # Preserve the table headers even when no reads pass the five-site checks.
    read_df = pd.DataFrame(read_data, columns=[
        'Read_Name', 'A_Count', 'G_Count', 'Other_Count', 'Pattern', 'Editing_Status', 'Total_Positions'
    ])
    if not EXCEL_AVAILABLE:
        print("\nWarning: Excel output not available. Saving as TSV instead.")
        # Save as TSV
        read_df.to_csv(output_file.replace('.xlsx', '_reads.tsv'), sep='\t', index=False)
        
        summary_df = pd.DataFrame([summary])
        summary_df.to_csv(output_file.replace('.xlsx', '_summary.tsv'), na_rep='Unavailable', sep='\t', index=False)
        
        print(f"Saved: {output_file.replace('.xlsx', '_reads.tsv')}")
        print(f"Saved: {output_file.replace('.xlsx', '_summary.tsv')}")
        return
    
    print(f"\nSaving to Excel: {output_file}")
    
    try:
        # Create Excel writer
        with pd.ExcelWriter(output_file, engine='openpyxl') as writer:
            
            # Sheet 1: Per-read data
            print("  Writing Sheet 1: Individual_Reads...")
            read_df.to_excel(writer, sheet_name='Individual_Reads', index=False)
            
            # Sheet 2: Summary statistics
            print("  Writing Sheet 2: Summary...")
            summary_rows = [
                {'Category': 'READ COUNTS', 'Metric': '', 'Value': ''},
                {'Category': '', 'Metric': 'Total Reads in Region', 'Value': summary['Total_Reads_In_Region']},
                {'Category': '', 'Metric': 'Reads Analyzed', 'Value': summary['Reads_Analyzed']},
                {'Category': '', 'Metric': 'Reads Skipped', 'Value': summary['Reads_Skipped']},
                {'Category': '', 'Metric': '', 'Value': ''},
                
                {'Category': 'READ-LEVEL EDITING', 'Metric': '', 'Value': ''},
                {'Category': '', 'Metric': 'Unedited Reads (all A)', 'Value': summary['Unedited_Reads']},
                {'Category': '', 'Metric': 'Edited Reads (>=1 G)', 'Value': summary['Edited_Reads']},
                {'Category': '', 'Metric': 'Read-Level Editing Efficiency', 'Value': f"{percent_text(summary['Read_Level_Editing_Efficiency'])}"},
                {'Category': '', 'Metric': '  Formula: Edited Reads / Reads Analyzed', 'Value': ''},
                {'Category': '', 'Metric': '', 'Value': ''},
                
                {'Category': 'BASE-LEVEL STATISTICS', 'Metric': '', 'Value': ''},
                {'Category': '', 'Metric': 'Positions Analyzed', 'Value': ', '.join(map(str, positions))},
                {'Category': '', 'Metric': 'Number of Positions', 'Value': summary['Total_Positions_Checked']},
                {'Category': '', 'Metric': 'Total Bases Checked', 'Value': summary['Total_Bases_Checked']},
                {'Category': '', 'Metric': '', 'Value': ''},
                {'Category': '', 'Metric': 'Total A Count', 'Value': summary['Total_A_Count']},
                {'Category': '', 'Metric': 'Total G Count', 'Value': summary['Total_G_Count']},
                {'Category': '', 'Metric': 'Total Other Bases', 'Value': summary['Total_Other_Count']},
                {'Category': '', 'Metric': '', 'Value': ''},
                {'Category': '', 'Metric': 'Percent A', 'Value': f"{percent_text(summary['Percent_A'])}"},
                {'Category': '', 'Metric': 'Percent G', 'Value': f"{percent_text(summary['Percent_G'])}"},
                {'Category': '', 'Metric': 'Percent Other', 'Value': f"{percent_text(summary['Percent_Other'])}"},
                {'Category': '', 'Metric': '', 'Value': ''},
                {'Category': '', 'Metric': 'Base-Level Editing Efficiency', 'Value': f"{percent_text(summary['Base_Level_Editing_Efficiency'])}"},
                {'Category': '', 'Metric': '  Formula: G / (A + G)', 'Value': ''},
            ]
            
            summary_df = pd.DataFrame(summary_rows)
            summary_df.to_excel(writer, sheet_name='Summary', index=False)
            
            # Sheet 3: Editing status distribution
            print("  Writing Sheet 3: Editing_Distribution...")
            if read_df.empty:
                edited_dist = pd.DataFrame(columns=['Editing_Status', 'Count', 'Percentage'])
            else:
                edited_dist = read_df['Editing_Status'].value_counts().reset_index()
                edited_dist.columns = ['Editing_Status', 'Count']
                edited_dist['Percentage'] = (edited_dist['Count'] / len(read_df) * 100).round(2)
            edited_dist.to_excel(writer, sheet_name='Editing_Distribution', index=False)
            
            # Format sheets
            print("  Formatting sheets...")
            workbook = writer.book
            
            # Format Individual_Reads sheet
            ws_reads = workbook['Individual_Reads']
            
            # Header formatting
            header_fill = PatternFill(start_color='366092', end_color='366092', fill_type='solid')
            header_font = Font(color='FFFFFF', bold=True)
            
            for cell in ws_reads[1]:
                cell.fill = header_fill
                cell.font = header_font
                cell.alignment = Alignment(horizontal='center', vertical='center')
            
            # Color code editing status
            for row in ws_reads.iter_rows(min_row=2):
                status_cell = row[5]  # Editing_Status column
                if status_cell.value == 'Edited':
                    for cell in row:
                        cell.fill = PatternFill(start_color='E6F4EA', end_color='E6F4EA', fill_type='solid')
                elif status_cell.value == 'Unedited':
                    for cell in row:
                        cell.fill = PatternFill(start_color='FCE8E6', end_color='FCE8E6', fill_type='solid')
            
            # Auto-adjust column widths
            for column in ws_reads.columns:
                max_length = 0
                column_letter = column[0].column_letter
                for cell in column:
                    try:
                        if cell.value:
                            max_length = max(max_length, len(str(cell.value)))
                    except:
                        pass
                adjusted_width = min(max_length + 2, 50)
                ws_reads.column_dimensions[column_letter].width = adjusted_width
            
            # Format Summary sheet
            ws_summary = workbook['Summary']
            
            # Header formatting
            for cell in ws_summary[1]:
                cell.fill = header_fill
                cell.font = header_font
                cell.alignment = Alignment(horizontal='center', vertical='center')
            
            # Format category headers and key metrics
            bold_font = Font(bold=True)
            category_fill = PatternFill(start_color='D9EAD3', end_color='D9EAD3', fill_type='solid')
            
            for row in ws_summary.iter_rows(min_row=2):
                # Category headers
                if row[0].value:
                    row[0].font = Font(bold=True, size=11)
                    row[0].fill = category_fill
                
                # Highlight editing efficiency metrics
                if row[1].value and 'Editing Efficiency' in str(row[1].value):
                    row[1].font = Font(bold=True, color='FF0000')
                    row[2].font = Font(bold=True, color='FF0000', size=12)
            
            # Auto-adjust column widths
            for column in ws_summary.columns:
                max_length = 0
                column_letter = column[0].column_letter
                for cell in column:
                    try:
                        if cell.value:
                            max_length = max(max_length, len(str(cell.value)))
                    except:
                        pass
                adjusted_width = min(max_length + 2, 50)
                ws_summary.column_dimensions[column_letter].width = adjusted_width
            
            # Format Editing_Distribution sheet
            ws_dist = workbook['Editing_Distribution']
            
            for cell in ws_dist[1]:
                cell.fill = header_fill
                cell.font = header_font
                cell.alignment = Alignment(horizontal='center', vertical='center')
            
            for column in ws_dist.columns:
                max_length = 0
                column_letter = column[0].column_letter
                for cell in column:
                    try:
                        if cell.value:
                            max_length = max(max_length, len(str(cell.value)))
                    except:
                        pass
                adjusted_width = min(max_length + 2, 30)
                ws_dist.column_dimensions[column_letter].width = adjusted_width
        
        # Verify file was created
        if os.path.exists(output_file):
            size = os.path.getsize(output_file)
            print(f"\nSuccess! Excel file saved:")
            print(f"  File: {output_file}")
            print(f"  Size: {size:,} bytes")
            print(f"  Sheets: Individual_Reads, Summary, Editing_Distribution")
        else:
            print(f"\nError: File was not created")
            
    except Exception as e:
        print(f"\nError saving Excel file: {e}")
        import traceback
        traceback.print_exc()
        
        # Fallback to TSV
        print("\nFalling back to TSV format...")
        read_df.to_csv(output_file.replace('.xlsx', '_reads.tsv'), sep='\t', index=False)
        
        summary_df = pd.DataFrame([summary])
        summary_df.to_csv(output_file.replace('.xlsx', '_summary.tsv'), na_rep='Unavailable', sep='\t', index=False)
        
        print(f"Saved: {output_file.replace('.xlsx', '_reads.tsv')}")
        print(f"Saved: {output_file.replace('.xlsx', '_summary.tsv')}")

def print_summary(summary, positions):
    """Print summary statistics to console"""
    print(f"\n{'='*60}")
    print("SUMMARY STATISTICS")
    print(f"{'='*60}")
    
    print(f"\nPositions analyzed: {', '.join(map(str, positions))}")
    print(f"Total reads in region: {summary['Total_Reads_In_Region']:,}")
    print(f"Reads analyzed: {summary['Reads_Analyzed']:,}")
    print(f"Reads skipped: {summary['Reads_Skipped']:,}")
    
    print(f"\n{'='*60}")
    print("READ-LEVEL EDITING (Most biologically relevant)")
    print(f"{'='*60}")
    if summary['Reads_Analyzed'] == 0:
        print("Editing efficiencies: Unavailable (no eligible reads)")
        return
    print(f"Unedited reads (all A): {summary['Unedited_Reads']:,} ({summary['Unedited_Reads']/summary['Reads_Analyzed']*100:.2f}%)")
    print(f"Edited reads (>=1 G):   {summary['Edited_Reads']:,} ({summary['Edited_Reads']/summary['Reads_Analyzed']*100:.2f}%)")
    print(f"\n>>> READ-LEVEL EDITING EFFICIENCY: {percent_text(summary['Read_Level_Editing_Efficiency'])} <<<")
    print(f"    (Edited reads / Reads analyzed)")
    
    print(f"\n{'='*60}")
    print("BASE-LEVEL STATISTICS (For reference)")
    print(f"{'='*60}")
    print(f"Total bases checked: {summary['Total_Bases_Checked']:,}")
    print(f"  A count: {summary['Total_A_Count']:,} ({percent_text(summary['Percent_A'])})")
    print(f"  G count: {summary['Total_G_Count']:,} ({percent_text(summary['Percent_G'])})")
    print(f"  Other:   {summary['Total_Other_Count']:,} ({percent_text(summary['Percent_Other'])})")
    
    print(f"\nBase-level editing efficiency: {percent_text(summary['Base_Level_Editing_Efficiency'])}")
    print(f"  (G / (A + G))")
    print(f"{'='*60}\n")

def main():
    parser = argparse.ArgumentParser(
        description='Count A and G bases at specific positions for each read',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Example usage:
  python count_AG_per_read.py \\
      --bam sample.filtered.bam \\
      --output results/sample_AG_counts.xlsx

  python count_AG_per_read.py \\
      --bam sample.bam \\
      --positions 238,241,242,243,244 \\
      --min-mapq 30 \\
      --min-base-quality 30 \\
      --output results/sample_AG_counts.xlsx

Output:
  Excel file with three sheets:
    1. Individual_Reads: read name, A count, G count, pattern, editing status
    2. Summary: read-level and base-level editing efficiency
    3. Editing_Distribution: count of edited vs unedited reads
    
Note:
  Read-level editing efficiency is more biologically relevant when single
  editing events affect gene stability. It measures the percentage of
  transcripts that contain at least one A-to-G edit.
        """
    )
    
    parser.add_argument('--bam', required=True,
                        help='Input BAM file')
    parser.add_argument('--ref', default='DUX4_PAS_Unedited',
                        help='Reference name (default: DUX4_PAS_Unedited)')
    parser.add_argument('--positions', default='238,241,242,243,244',
                        help='Positions to analyze (1-based, comma-separated, default: 238,241,242,243,244)')
    parser.add_argument('--min-mapq', type=int, default=30,
                        help='Minimum MAPQ (default: 30)')
    parser.add_argument('--min-base-quality', type=int, default=30,
                        help='Minimum base quality (default: 30)')
    parser.add_argument('--output', required=True,
                        help='Output Excel file path')
    
    args = parser.parse_args()
    
    # Check if BAM file exists
    if not os.path.exists(args.bam):
        print(f"Error: BAM file not found: {args.bam}")
        sys.exit(1)
    
    # Parse positions
    positions = [int(p) for p in args.positions.split(',')]
    
    print(f"\n{'='*60}")
    print("A/G Base Counting Analysis")
    print(f"{'='*60}")
    print(f"BAM file: {args.bam}")
    print(f"Reference: {args.ref}")
    print(f"Positions: {positions}")
    print(f"Output: {args.output}")
    
    # Create output directory if needed
    output_dir = os.path.dirname(args.output)
    if output_dir and not os.path.exists(output_dir):
        os.makedirs(output_dir)
        print(f"Created output directory: {output_dir}")
    
    # Count bases per read
    read_data, summary = count_bases_per_read(
        args.bam, 
        args.ref, 
        positions,
        args.min_mapq,
        args.min_base_quality
    )
    
    # Print summary
    print_summary(summary, positions)
    
    # Save to Excel
    save_to_excel(read_data, summary, args.output, positions)
    
    print(f"\nAnalysis complete!")
    print(f"Total reads analyzed: {summary['Reads_Analyzed']:,}")
    print(f"Read-level editing efficiency: {percent_text(summary['Read_Level_Editing_Efficiency'])}")
    print(f"Base-level editing efficiency: {percent_text(summary['Base_Level_Editing_Efficiency'])}\n")

if __name__ == '__main__':
    main()