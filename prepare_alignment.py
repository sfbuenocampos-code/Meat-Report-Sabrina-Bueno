# 6.1 Multiple Sequence Alignment
# Prepare protein sequences for alignment

from Bio import SeqIO
from pathlib import Path

# Combine protein sequences
# Define input files

base_dir = Path(__file__).resolve().parent

# Locate the original protein FASTA files
representative_file = base_dir.parent / "predicted_proteins.fasta"
reference_file = base_dir.parent / "Blast_analysis" / "reference_proteins.fasta"
outgroup_file = base_dir.parent / "Blast_analysis" / "outgroup.fasta"

# 6.2 Read protein sequences
representative_records = list(
    SeqIO.parse(representative_file, "fasta")
)

reference_records = list(
    SeqIO.parse(reference_file, "fasta")
)

outgroup_records = list(
    SeqIO.parse(outgroup_file, "fasta")
)

# Check the number of sequences in each file
print("\nProtein sequence for alignment")

print("Representative sequences:", len(representative_records))
print("Reference sequences:", len(reference_records))
print("Ourgroup sequences:", len(outgroup_records))

# 6.3 Combine protein sequences
combined_records = (
    representative_records +
    reference_records +
    outgroup_records
)

print("Total sequences:", len(combined_records))

# Export the combined protein sequences
SeqIO.write(
    combined_records,
    base_dir / "combined_protein.fasta",
    "fasta"

)

print("Combine protein FASTA file saved.")

# 6.4 Prepare informative sequence labels
# Rename reference proteins sequences

for record in reference_records:
    # Extract the organism name from the FASTA description
    organism = record.description.split("[")[-1].split("]")[0]

    # Replace spaces with underscores
    organism = organism.replace(" ", "_")

    # Combine the organism name and accession number
    record.id = organism + "_" + record.id

    # Remove the original description
    record.description = ""

    print(record.id)

# 6.5 Rename the outgroup sequence
for record in outgroup_records:
    # Add an informative label to identify the outgroup
    record.id = "OUTGROUP_Escherichia_coli_" + record.id

    # Remove the original description
    record.description = ""

    print(record.id)

# 6.6 Export labelled protein sequences
# Combine the sequence records with informative labels

labelled_records = (
    representative_records +
    reference_records +
    outgroup_records
)

# Save the labelled proteins sequences
SeqIO.write(
    labelled_records,
    base_dir / "labelled_proteins.fasta",
    "fasta"
)

print("\nLabelled protein sequences:", len(labelled_records))
print("Labelled protein FASTA file saved.")
