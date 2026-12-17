#!/usr/bin/env python3
# Summarise complete five-site editing patterns by input group.
# Requires Python 3, pysam, openpyxl.
# Input: Indexed *.filtered.bam files
# Output via step 06: results/editing_pattern TSV and Excel tables
# Targets: 238, 241, 242, 243 and 244 (1-based). Five callable positions, MAPQ and base quality at least 30.
"""
Analyze base editing patterns at positions 238, 241-244 (5 positions)
Supports both single-condition and multi-condition samples
Outputs both TSV and Excel formats with individual and merged results
FIXED VERSION: Added data validation for merged results
"""

import pysam
import sys
import os
from collections import Counter, defaultdict
import argparse
from pathlib import Path
import re

# Try to import openpyxl for Excel output
try:
    from openpyxl import Workbook
    from openpyxl.styles import Font, Alignment, PatternFill
    from openpyxl.utils import get_column_letter
    EXCEL_AVAILABLE = True
except ImportError:
    EXCEL_AVAILABLE = False
    print("Warning: openpyxl not available. Excel output will be disabled.")
    print("Install with: pip install openpyxl")

# Directories to exclude when searching for BAM files
EXCLUDE_DIRS = {'logs', 'stats', 'summary', 'results'}

def get_base_at_position(read, ref_pos, ref_name, min_base_qual=30):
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

def analyze_single_bam(bam_file, ref_name, positions, min_mapq=30, min_base_qual=30):
    """Analyze editing patterns in a single BAM file"""
    bam = pysam.AlignmentFile(bam_file, "rb")
    
    pattern_counts = Counter()
    total_reads = 0
    skipped_reads = 0
    low_qual_bases = 0
    
    start = min(positions) - 1
    end = max(positions) + 1  # Historical v1 fetch extends through 245. Only the five targets are scored.
    
    for read in bam.fetch(ref_name, start, end):
        if (read.is_unmapped or read.is_secondary or 
            read.is_supplementary or read.is_qcfail):
            continue
        
        if read.mapping_quality < min_mapq:
            skipped_reads += 1
            continue
        
        bases = []
        # A missing call at any target excludes this read from all pattern percentages.
        all_covered = True
        
        for pos in positions:
            base = get_base_at_position(read, pos - 1, ref_name, min_base_qual)
            if base is None:
                all_covered = False
                low_qual_bases += 1
                break
            bases.append(base)
        
        if all_covered:
            pattern = ''.join(bases)
            pattern_counts[pattern] += 1
            total_reads += 1
        else:
            skipped_reads += 1
    
    bam.close()
    
    stats = {
        'total_reads': total_reads,
        'skipped_reads': skipped_reads,
        'low_qual_bases': low_qual_bases
    }
    
    return pattern_counts, stats

def extract_condition_from_filename(filename):
    """Extract condition from filename
    
    Priority order (check in this order):
    1. Control samples (ctrl_...) -> extract specific control type
    2. Blasts
    3. Tubes (non-control)
    4. MOI variants
    5. Clone variants
    6. Custom extraction
    """
    basename = os.path.basename(filename)
    basename_lower = basename.lower()
    
    # Check for control samples FIRST (before checking for tube/blast)
    if 'ctrl' in basename_lower or basename_lower.startswith('ctrl'):
        # Extract control type
        if 'blast' in basename_lower:
            return 'ctrl_blasts'
        elif 'tube' in basename_lower:
            return 'ctrl_tubes'
        else:
            # Generic control
            return 'control'
    
    # Non-control samples
    if 'blast' in basename_lower:
        return 'blasts'
    elif 'tube' in basename_lower:
        return 'tubes'
    elif 'MOI' in basename or 'moi' in basename:
        match = re.search(r'MOI[_-](\d+)', basename, re.IGNORECASE)
        if match:
            return f'MOI_{match.group(1)}'
    elif 'cl' in basename_lower:
        match = re.search(r'cl(\d+)', basename, re.IGNORECASE)
        if match:
            return f'clone_{match.group(1)}'
    
    return basename.replace('.filtered.bam', '').replace('.sorted.bam', '').replace('.bam', '')

def find_bam_files(input_path, pattern='*.filtered.bam'):
    """Find BAM files, excluding logs/stats/summary directories"""
    path = Path(input_path)
    
    if path.is_file():
        condition = extract_condition_from_filename(str(path))
        return {condition: [str(path)]}
    
    elif path.is_dir():
        bam_files = defaultdict(list)
        
        for bam_file in sorted(path.glob(pattern)):
            # Check if in excluded directory
            is_excluded = False
            for parent in bam_file.parents:
                if parent.name in EXCLUDE_DIRS:
                    is_excluded = True
                    break
            
            if not is_excluded:
                condition = extract_condition_from_filename(str(bam_file))
                bam_files[condition].append(str(bam_file))
        
        return dict(bam_files)
    else:
        raise ValueError(f"Input path not found: {input_path}")

def calculate_position_specific_editing(pattern_counts, total_reads, positions):
    """Calculate editing efficiency at each position"""
    position_stats = {}
    
    for i, pos in enumerate(positions):
        base_counts = Counter()
        
        for pattern, count in pattern_counts.items():
            if i < len(pattern):
                base = pattern[i]
                base_counts[base] += count
        
        a_count = base_counts.get('A', 0)
        g_count = base_counts.get('G', 0)
        other_count = sum(c for b, c in base_counts.items() if b not in ['A', 'G'])
        
        editing_pct = (g_count / total_reads * 100) if total_reads > 0 else 0
        
        position_stats[pos] = {
            'A': a_count,
            'G': g_count,
            'other': other_count,
            'total': total_reads,
            'editing_pct': editing_pct,
            'A_pct': (a_count / total_reads * 100) if total_reads > 0 else 0
        }
    
    return position_stats

def count_edits_in_pattern(pattern):
    """Count number of G's (edits) in pattern"""
    return sum(1 for b in pattern if b == 'G')

def validate_merged_results(merged_results, positions):
    """Validate that merged_results data is consistent"""
    print(f"\n{'='*80}")
    print("DATA VALIDATION")
    print(f"{'='*80}")
    
    all_valid = True
    for condition, (pattern_counts, stats) in merged_results.items():
        total_reads_from_stats = stats['total_reads']
        total_reads_from_patterns = sum(pattern_counts.values())
        
        print(f"\nCondition: {condition}")
        print(f"  Stats total_reads: {total_reads_from_stats:,}")
        print(f"  Patterns sum: {total_reads_from_patterns:,}")
        
        if total_reads_from_patterns != total_reads_from_stats:
            print(f"  WARNING: MISMATCH! Difference: {total_reads_from_patterns - total_reads_from_stats:,}")
            all_valid = False
        else:
            print(f"  Consistent")
    
    print(f"{'='*80}\n")
    return all_valid

def print_detailed_results(pattern_counts, stats, positions, sample_name, min_base_qual):
    """Print detailed analysis results"""
    total_reads = stats['total_reads']
    
    print(f"\n{'='*80}")
    print(f"Sample: {sample_name}")
    print(f"{'='*80}")
    print(f"Edit positions (1-based): {positions}")
    print(f"Minimum base quality: Q{min_base_qual}")
    print(f"\nReads analyzed: {total_reads:,}")
    print(f"Reads skipped: {stats['skipped_reads']:,}")
    
    if total_reads == 0:
        print("\nWarning: No reads found covering all positions!")
        return
    
    # Position-specific editing
    print(f"\n{'-'*80}")
    print("Position-Specific Editing Efficiency:")
    print(f"{'-'*80}")
    print(f"{'Position':<10} {'A (unedited)':<20} {'G (edited)':<20} {'Editing %':<15}")
    print(f"{'-'*80}")
    
    pos_stats = calculate_position_specific_editing(pattern_counts, total_reads, positions)
    
    for pos in positions:
        stats_pos = pos_stats[pos]
        print(f"{pos:<10} {stats_pos['A']:>8} ({stats_pos['A_pct']:>5.2f}%)    "
              f"{stats_pos['G']:>8} ({stats_pos['editing_pct']:>5.2f}%)    "
              f"{stats_pos['editing_pct']:>6.2f}%")
    
    # Summary statistics
    total_edits = sum(count_edits_in_pattern(p) * c for p, c in pattern_counts.items())
    max_possible = total_reads * len(positions)
    overall_efficiency = (total_edits / max_possible * 100) if max_possible > 0 else 0
    
    complete_pattern = 'G' * len(positions)
    complete_edits = pattern_counts.get(complete_pattern, 0)
    complete_pct = (complete_edits / total_reads * 100) if total_reads > 0 else 0
    
    no_edit_pattern = 'A' * len(positions)
    no_edits = pattern_counts.get(no_edit_pattern, 0)
    no_edit_pct = (no_edits / total_reads * 100) if total_reads > 0 else 0
    
    print(f"\nSummary Statistics:")
    print(f"  Overall editing efficiency: {overall_efficiency:.2f}%")
    print(f"  Complete editing (all 5 positions): {complete_pct:.2f}% ({complete_edits:,} reads)")
    print(f"  No editing (all remain A): {no_edit_pct:.2f}% ({no_edits:,} reads)")

def save_to_tsv(individual_results, merged_results, positions, output_file, sample_name):
    """Save results to TSV file"""
    with open(output_file, 'w') as f:
        f.write(f"# Sample: {sample_name}\n")
        f.write(f"# Positions analyzed: {','.join(map(str, positions))}\n")
        f.write(f"#\n")
        
        # Individual replicates
        f.write("# INDIVIDUAL REPLICATES - Position-specific editing\n")
        f.write("Condition\tReplicate\tPosition\tA_count\tA_pct\tG_count\tG_pct\tOther\tTotal\tEditing_pct\n")
        
        for condition in sorted(individual_results.keys()):
            for replicate_name, (pattern_counts, stats) in individual_results[condition].items():
                total_reads = stats['total_reads']
                pos_stats = calculate_position_specific_editing(pattern_counts, total_reads, positions)
                
                for pos in positions:
                    ps = pos_stats[pos]
                    f.write(f"{condition}\t{replicate_name}\t{pos}\t{ps['A']}\t{ps['A_pct']:.2f}\t"
                           f"{ps['G']}\t{ps['editing_pct']:.2f}\t{ps['other']}\t"
                           f"{ps['total']}\t{ps['editing_pct']:.2f}\n")
        
        # Merged results
        f.write("\n# MERGED (ALL REPLICATES) - Position-specific editing\n")
        f.write("Condition\tPosition\tA_count\tA_pct\tG_count\tG_pct\tOther\tTotal\tEditing_pct\n")
        
        for condition in sorted(merged_results.keys()):
            pattern_counts, stats = merged_results[condition]
            total_reads = stats['total_reads']
            pos_stats = calculate_position_specific_editing(pattern_counts, total_reads, positions)
            
            for pos in positions:
                ps = pos_stats[pos]
                f.write(f"{condition}\t{pos}\t{ps['A']}\t{ps['A_pct']:.2f}\t"
                       f"{ps['G']}\t{ps['editing_pct']:.2f}\t{ps['other']}\t"
                       f"{ps['total']}\t{ps['editing_pct']:.2f}\n")
        
        # Pattern distribution - Individual
        f.write("\n# INDIVIDUAL REPLICATES - Pattern distribution\n")
        f.write("Condition\tReplicate\tPattern\tCount\tPercentage\tNum_edits\n")
        
        for condition in sorted(individual_results.keys()):
            for replicate_name, (pattern_counts, stats) in individual_results[condition].items():
                total_reads = stats['total_reads']
                for pattern, count in sorted(pattern_counts.items(), key=lambda x: x[1], reverse=True):
                    percentage = (count / total_reads * 100) if total_reads > 0 else 0
                    num_edits = count_edits_in_pattern(pattern)
                    f.write(f"{condition}\t{replicate_name}\t{pattern}\t{count}\t{percentage:.2f}\t{num_edits}\n")
        
        # Pattern distribution - Merged
        f.write("\n# MERGED (ALL REPLICATES) - Pattern distribution\n")
        f.write("Condition\tPattern\tCount\tPercentage\tNum_edits\n")
        
        for condition in sorted(merged_results.keys()):
            pattern_counts, stats = merged_results[condition]
            total_reads = stats['total_reads']
            for pattern, count in sorted(pattern_counts.items(), key=lambda x: x[1], reverse=True):
                percentage = (count / total_reads * 100) if total_reads > 0 else 0
                num_edits = count_edits_in_pattern(pattern)
                f.write(f"{condition}\t{pattern}\t{count}\t{percentage:.2f}\t{num_edits}\n")
    
    print(f"\nTSV results saved to: {output_file}")

def save_to_excel(individual_results, merged_results, positions, output_file, sample_name):
    """Save results to Excel file with multiple sheets"""
    if not EXCEL_AVAILABLE:
        print("Warning: Excel output skipped (openpyxl not installed)")
        return
    
    wb = Workbook()
    
    # Remove default sheet
    if 'Sheet' in wb.sheetnames:
        wb.remove(wb['Sheet'])
    
    # Header styles
    header_fill = PatternFill(start_color="366092", end_color="366092", fill_type="solid")
    header_font = Font(bold=True, color="FFFFFF")
    header_alignment = Alignment(horizontal="center", vertical="center")
    
    subheader_fill = PatternFill(start_color="B4C7E7", end_color="B4C7E7", fill_type="solid")
    subheader_font = Font(bold=True)
    
    # Sheet 1: Summary (Merged results)
    ws_summary = wb.create_sheet("Summary_Merged")
    ws_summary.append([f"Sample: {sample_name}"])
    ws_summary.append([f"Positions: {','.join(map(str, positions))}"])
    ws_summary.append([])
    
    # Merged position-specific editing
    ws_summary.append(["Position-Specific Editing (Merged Replicates)"])
    ws_summary["A4"].font = subheader_font
    ws_summary["A4"].fill = subheader_fill
    
    header_row = ["Condition", "Position", "A_count", "A_%", "G_count", "G_%", "Other", "Total", "Editing_%"]
    ws_summary.append(header_row)
    
    for col_num, header in enumerate(header_row, 1):
        cell = ws_summary.cell(row=5, column=col_num)
        cell.font = header_font
        cell.fill = header_fill
        cell.alignment = header_alignment
    
    row_num = 6
    for condition in sorted(merged_results.keys()):
        pattern_counts, stats = merged_results[condition]
        total_reads = stats['total_reads']
        pos_stats = calculate_position_specific_editing(pattern_counts, total_reads, positions)
        
        for pos in positions:
            ps = pos_stats[pos]
            ws_summary.append([
                condition, pos, ps['A'], f"{ps['A_pct']:.2f}", 
                ps['G'], f"{ps['editing_pct']:.2f}", ps['other'], 
                ps['total'], f"{ps['editing_pct']:.2f}"
            ])
            row_num += 1
    
    # Adjust column widths
    for col in ws_summary.columns:
        max_length = 0
        column = col[0].column_letter
        for cell in col:
            try:
                if len(str(cell.value)) > max_length:
                    max_length = len(cell.value)
            except:
                pass
        adjusted_width = min(max_length + 2, 20)
        ws_summary.column_dimensions[column].width = adjusted_width
    
    # Sheet 2: Individual Replicates
    ws_individual = wb.create_sheet("Individual_Replicates")
    ws_individual.append([f"Sample: {sample_name}"])
    ws_individual.append([f"Positions: {','.join(map(str, positions))}"])
    ws_individual.append([])
    
    ws_individual.append(["Position-Specific Editing (Individual Replicates)"])
    ws_individual["A4"].font = subheader_font
    ws_individual["A4"].fill = subheader_fill
    
    header_row = ["Condition", "Replicate", "Position", "A_count", "A_%", "G_count", "G_%", "Other", "Total", "Editing_%"]
    ws_individual.append(header_row)
    
    for col_num, header in enumerate(header_row, 1):
        cell = ws_individual.cell(row=5, column=col_num)
        cell.font = header_font
        cell.fill = header_fill
        cell.alignment = header_alignment
    
    for condition in sorted(individual_results.keys()):
        for replicate_name, (pattern_counts, stats) in individual_results[condition].items():
            total_reads = stats['total_reads']
            pos_stats = calculate_position_specific_editing(pattern_counts, total_reads, positions)
            
            for pos in positions:
                ps = pos_stats[pos]
                ws_individual.append([
                    condition, replicate_name, pos, ps['A'], f"{ps['A_pct']:.2f}", 
                    ps['G'], f"{ps['editing_pct']:.2f}", ps['other'], 
                    ps['total'], f"{ps['editing_pct']:.2f}"
                ])
    
    # Adjust column widths
    for col in ws_individual.columns:
        max_length = 0
        column = col[0].column_letter
        for cell in col:
            try:
                if len(str(cell.value)) > max_length:
                    max_length = len(cell.value)
            except:
                pass
        adjusted_width = min(max_length + 2, 25)
        ws_individual.column_dimensions[column].width = adjusted_width
    
    # Sheet 3: Comparison (if multiple conditions)
    if len(merged_results) > 1:
        ws_compare = wb.create_sheet("Comparison")
        ws_compare.append([f"Sample: {sample_name}"])
        ws_compare.append(["Editing Efficiency Comparison by Position"])
        ws_compare.append([])
        
        # Create comparison table
        header_row = ["Position"] + sorted(merged_results.keys())
        ws_compare.append(header_row)
        
        for col_num, header in enumerate(header_row, 1):
            cell = ws_compare.cell(row=4, column=col_num)
            cell.font = header_font
            cell.fill = header_fill
            cell.alignment = header_alignment
        
        for pos in positions:
            row_data = [pos]
            for condition in sorted(merged_results.keys()):
                pattern_counts, stats = merged_results[condition]
                total_reads = stats['total_reads']
                pos_stats = calculate_position_specific_editing(pattern_counts, total_reads, positions)
                editing_pct = pos_stats[pos]['editing_pct']
                row_data.append(f"{editing_pct:.2f}%")
            ws_compare.append(row_data)
        
        # Adjust column widths
        for col in ws_compare.columns:
            max_length = 0
            column = col[0].column_letter
            for cell in col:
                try:
                    if len(str(cell.value)) > max_length:
                        max_length = len(cell.value)
                except:
                    pass
            adjusted_width = min(max_length + 2, 20)
            ws_compare.column_dimensions[column].width = adjusted_width
    
    # Sheet 4: Pattern Distribution (Merged)
    ws_patterns = wb.create_sheet("Patterns_Merged")
    ws_patterns.append([f"Sample: {sample_name}"])
    ws_patterns.append(["Editing Pattern Distribution (Merged)"])
    ws_patterns.append([])
    
    header_row = ["Condition", "Pattern", "Count", "Percentage", "Num_Edits"]
    ws_patterns.append(header_row)
    
    for col_num, header in enumerate(header_row, 1):
        cell = ws_patterns.cell(row=4, column=col_num)
        cell.font = header_font
        cell.fill = header_fill
        cell.alignment = header_alignment
    
    for condition in sorted(merged_results.keys()):
        pattern_counts, stats = merged_results[condition]
        total_reads = stats['total_reads']
        
        for pattern, count in sorted(pattern_counts.items(), key=lambda x: x[1], reverse=True):
            percentage = (count / total_reads * 100) if total_reads > 0 else 0
            num_edits = count_edits_in_pattern(pattern)
            ws_patterns.append([condition, pattern, count, f"{percentage:.2f}%", num_edits])
    
    # Adjust column widths
    for col in ws_patterns.columns:
        max_length = 0
        column = col[0].column_letter
        for cell in col:
            try:
                if len(str(cell.value)) > max_length:
                    max_length = len(cell.value)
            except:
                pass
        adjusted_width = min(max_length + 2, 20)
        ws_patterns.column_dimensions[column].width = adjusted_width
    
    # Save workbook
    wb.save(output_file)
    print(f"Excel results saved to: {output_file}")

def main():
    parser = argparse.ArgumentParser(
        description='Analyze base editing patterns at positions 238, 241-244',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Single BAM file
  python analyze_editing_patterns_v1.py sample.filtered.bam --output-dir results
  
  # Directory with multiple conditions
  python analyze_editing_patterns_v1.py ../07_alignment_merged_filter/sample_example/ \\
      --output-dir ../08_editing_analysis/results --compare
  
  # Output both TSV and Excel
  python analyze_editing_patterns_v1.py sample_dir/ --output-dir results --excel
        """
    )
    
    parser.add_argument('input', 
                       help='Input BAM file or directory containing BAM files')
    parser.add_argument('--ref', default='DUX4_PAS_Unedited',
                       help='Reference name (default: DUX4_PAS_Unedited)')
    parser.add_argument('--positions', default='238,241,242,243,244',
                       help='Positions to analyze, comma-separated (default: 238,241,242,243,244)')
    parser.add_argument('--min-mapq', type=int, default=30,
                       help='Minimum MAPQ (default: 30)')
    parser.add_argument('--min-base-quality', type=int, default=30,
                       help='Minimum base quality (default: 30, use 0 for no filter)')
    parser.add_argument('--pattern', default='*.filtered.bam',
                       help='BAM file pattern to search (default: *.filtered.bam)')
    parser.add_argument('--compare', action='store_true',
                       help='Compare conditions if multiple found')
    parser.add_argument('--excel', action='store_true',
                       help='Generate Excel output in addition to TSV')
    parser.add_argument('--output', 
                       help='Output file base name (without extension)')
    parser.add_argument('--output-dir', default='.',
                       help='Output directory (default: current directory)')
    parser.add_argument('--sample-name', 
                       help='Sample name for output (auto-detected if not provided)')
    
    args = parser.parse_args()
    
    # Parse positions
    positions = [int(p) for p in args.positions.split(',')]
    
    # Determine sample name
    if args.sample_name:
        sample_name = args.sample_name
    else:
        input_path = Path(args.input)
        if input_path.is_file():
            sample_name = input_path.stem.replace('.filtered', '').replace('.sorted', '')
        else:
            sample_name = input_path.name
    
    # Determine output files
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    
    if args.output:
        base_name = args.output
    else:
        base_name = f"{sample_name}_editing_analysis"
    
    tsv_file = output_dir / f"{base_name}.tsv"
    excel_file = output_dir / f"{base_name}.xlsx"
    
    print(f"{'='*80}")
    print(f"BASE EDITING PATTERN ANALYSIS")
    print(f"{'='*80}")
    print(f"Sample: {sample_name}")
    print(f"Input: {args.input}")
    print(f"Reference: {args.ref}")
    print(f"Positions: {positions}")
    print(f"Min MAPQ: {args.min_mapq}")
    print(f"Min base quality: Q{args.min_base_quality}")
    print(f"Output directory: {output_dir}")
    print(f"Output files: {base_name}.tsv" + (f", {base_name}.xlsx" if args.excel else ""))
    
    # Find BAM files
    try:
        bam_groups = find_bam_files(args.input, args.pattern)
    except ValueError as e:
        print(f"\nError: {e}")
        sys.exit(1)
    
    if not bam_groups:
        print(f"\nError: No BAM files found matching pattern: {args.pattern}")
        sys.exit(1)
    
    print(f"\nFound {len(bam_groups)} condition(s):")
    for condition, files in bam_groups.items():
        print(f"  - {condition}: {len(files)} file(s)")
    
    # Analyze each condition - keep individual AND merged results
    individual_results = {}  # {condition: {replicate_name: (pattern_counts, stats)}}
    merged_results = {}      # {condition: (merged_pattern_counts, merged_stats)}
    
    for condition, bam_files in sorted(bam_groups.items()):
        print(f"\n{'='*80}")
        print(f"Analyzing condition: {condition}")
        print(f"{'='*80}")
        print(f"Files: {len(bam_files)}")
        
        individual_results[condition] = {}
        merged_patterns = Counter()
        merged_stats = {
            'total_reads': 0,
            'skipped_reads': 0,
            'low_qual_bases': 0
        }
        
        for bam_file in bam_files:
            replicate_name = Path(bam_file).stem.replace('.filtered', '').replace('.sorted', '')
            print(f"\n  Processing: {replicate_name}")
            
            pattern_counts, stats = analyze_single_bam(
                bam_file, args.ref, positions, 
                args.min_mapq, args.min_base_quality
            )
            
            # Store individual results
            individual_results[condition][replicate_name] = (pattern_counts, stats)
            
            # Merge into condition total
            merged_patterns.update(pattern_counts)
            for key in merged_stats:
                merged_stats[key] += stats[key]
            
            print(f"    Reads: {stats['total_reads']:,}")
        
        # Store merged results
        merged_results[condition] = (merged_patterns, merged_stats)
        
        # Print summary for merged condition
        print(f"\n  Condition {condition} Summary (Merged):")
        print(f"    Total reads: {merged_stats['total_reads']:,}")
        print_detailed_results(merged_patterns, merged_stats, positions, 
                             f"{sample_name} - {condition} (Merged)", args.min_base_quality)
    
    # Validate merged results
    validate_merged_results(merged_results, positions)
    
    # Compare conditions if requested
    if args.compare and len(merged_results) > 1:
        print(f"\n{'='*80}")
        print("COMPARISON ACROSS CONDITIONS (Merged Data)")
        print(f"{'='*80}")
        
        # Simple comparison table
        print(f"\n{'-'*80}")
        print("Position-Specific Editing Efficiency:")
        print(f"{'-'*80}")
        
        header = f"{'Position':<10}"
        for condition in sorted(merged_results.keys()):
            header += f" {condition:<15}"
        print(header)
        print(f"{'-'*80}")
        
        for pos in positions:
            row = f"{pos:<10}"
            for condition in sorted(merged_results.keys()):
                pattern_counts, stats = merged_results[condition]
                total_reads = stats['total_reads']
                pos_stats = calculate_position_specific_editing(pattern_counts, total_reads, positions)
                
                if total_reads > 0:
                    editing_pct = pos_stats[pos]['editing_pct']
                    row += f" {editing_pct:>6.2f}%       "
                else:
                    row += f" {'N/A':<15}"
            print(row)
        print(f"{'-'*80}")
    
    # Save to files
    print(f"\n{'='*80}")
    print("Saving Results")
    print(f"{'='*80}")
    
    save_to_tsv(individual_results, merged_results, positions, str(tsv_file), sample_name)
    
    if args.excel:
        save_to_excel(individual_results, merged_results, positions, str(excel_file), sample_name)
    
    print(f"\n{'='*80}")
    print(f"Analysis complete!")
    print(f"Results saved to:")
    print(f"  - TSV: {tsv_file}")
    if args.excel:
        print(f"  - Excel: {excel_file}")
    print(f"{'='*80}")

if __name__ == '__main__':
    main()