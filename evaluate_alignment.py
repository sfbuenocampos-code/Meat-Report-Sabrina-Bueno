# 6.7 Evaluate alignment quality
from Bio import AlignIO
from Bio import SeqIO
from pathlib import Path
import pandas as pd

# 6.7.1 Read the multiple sequence alignment
base_dir = Path(__file__).resolve().parent

# Locate the alignment file
alignment_file = base_dir / "aligned_proteins.fasta"

# Read the protein alignment
alignment = AlignIO.read(alignment_file, "fasta")

# Calculate basic alignment statistics
number_sequences = len(alignment)
alignment_length = alignment.get_alignment_length()

print("\nMultiple sequence alignment summary")
print("Number of aligned sequences:", number_sequences)
print("Alignment length:", alignment_length)

# 6.8 Read original protein sequences
original_file = base_dir / "labelled_proteins.fasta"
original_records = list(SeqIO.parse(original_file, "fasta"))

# Store original sequences in a directory
original_sequences = {}

for record in original_records:
    original_sequences[record.id] = str(record.seq)

# 6.8.1 Validate sequence identifiers
original_ids = []

for record in original_records:
    original_ids.append(record.id)

aligned_ids = []

for record in alignment:
    aligned_ids.append(record.id)

print("\nAligment validation")

if sorted(original_ids) == sorted(aligned_ids):
    print("All original sequence identifiers are preserved.")
else:
    print("Sequence identifier mismatch.")

# 6.9 Validate amino acid sequences
matching_sequences = 0
for record in alignment:
    # Remove alignment gaps
    ungapped_sequence = str(record.seq).replace("-", "")

    # Compare with the original protein sequence
    if record.id in original_sequences:
        if ungapped_sequence == original_sequences[record.id]:
            matching_sequences += 1
        else:
            print("Sequence mismatch:", record.id)
    else:
        print("Unexpected identifier:", record.id)

print("Matching protein sequences:", matching_sequences)

if matching_sequences == number_sequences and sorted(original_ids) == sorted(aligned_ids):
    print("All original protein sequences are preserved.")
else:
    print("Protein sequence validation failed.")

# 6.9.1 Calcualate gap percentages
# Calculate gaps per sequence
gap_results = []

print("\nGap analysis per sequence")
for record in alignment:
    # Count alignment gaps
    gap_count = str(record.seq).count("-")

    # Calculate the gap percentage
    gap_percentage = (gap_count / alignment_length) * 100

    # Store the results
    gap_results.append({
        "sequence_id": record.id,
        "alignment_length": alignment_length,
        "gap_count": gap_count,
        "gap_percentage": round(gap_percentage, 2)
    })

    print(f"{record.id}: {gap_count} gaps ({gap_percentage:.2f}%)")
print("Total sequence gap records:", len(gap_results))

# 6.9.2 Calculate overall gap percentage
total_gaps = 0
for record in alignment:
    total_gaps += str(record.seq).count("-")

# Calculate the total numner of alignmnt cells
total_positions = number_sequences * alignment_length

# Calculate the overall gap percentage
overall_gap_percentage = (total_gaps / total_positions) * 100

print("\nOverall gap analysis")
print("Total alignment cells:", total_positions)
print("Total gaps:", total_gaps)
print(f"Overall gap percentage: {overall_gap_percentage:.2f}%")

# 6.9.3 Identity conserved and variable positions
# Classify alignment positions

conserved_positions = 0
variable_positions = 0
gap_positions = 0

for position in range(alignment_length):
    # Extract one alignment column
    column = alignment[:, position]
    # Classify the alignment column
    if "-" in column:
        gap_positions += 1
    elif len(set(column)) == 1:
        conserved_positions += 1
    else:
        variable_positions += 1
print("\nAlignment positions analysis")
print("Conserved positions:", conserved_positions)
print("Variable positions:", variable_positions)
print("Gap_containing positions:", gap_positions)

print("Total classified positions:",
      conserved_positions + variable_positions + gap_positions)

# 6.9.4 Calculate position percentages
conserved_percentage = (conserved_positions / alignment_length) * 100
variable_percentage = (variable_positions / alignment_length) * 100
gap_position_percentage = (gap_positions / alignment_length) * 100

print("\nAlignment position percentages")

print(f"Conserved positions: {conserved_percentage:.2f}%")
print(f"Variable positions: {variable_percentage:.2f}%")
print(f"Gap-containing positions: {gap_position_percentage:.2f}%")

# 6.9.5 Export alignment quality results
# Export individual gap statistics

gap_df = pd.DataFrame(gap_results)
gap_df.to_csv(base_dir / "sequence_gap_summary.csv",  index=False)
print("\nSequence gap summary saved.")

# 6.9.5 Export overall alignment quality statistics
alignment_summary = {
    "number_sequences": number_sequences,
    "alignment_length": alignment_length,
    "matching_sequences": matching_sequences,
    "total_alignments_cells": total_positions,
    "total_gaps": total_gaps,
    "overall_gap_percentage": round(overall_gap_percentage, 2),
    "conserved_positions": conserved_positions,
    "conserved_percentage": round(conserved_percentage, 2),
    "variable_positions": variable_positions,
    "variable_percentage": round(variable_percentage, 2),
    "gap_containing_positions": gap_positions,
    "gap_position_percentage": round(gap_position_percentage, 2),
    "gap_free_positions": conserved_positions + variable_positions
}

alignment_summary_df = pd.DataFrame([alignment_summary])
alignment_summary_df.to_csv(
    base_dir / "alignment_quality_summary.csv",
    index=False
)

print("Alignment quality summary saved.")
print("Alignment quality evaluation completed.")
