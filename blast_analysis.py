# Step 5. Investigate the bacterial taxa
# Blast results analysis

from Bio import SeqIO
import pandas as pd
import re
from Bio.Blast import NCBIXML
from pathlib import Path


# 5.2.1 Define imput files

# Use the script location so the code can run on other computers
base_dir = Path(__file__).resolve().parent

# Use the XML file because it contains detailed alignment information
blast_xml = base_dir / "blastp_all_results.xml"

# 5.2.2 Read and check BLASTP results

# Read the XML file using Biopython
with open(blast_xml, "r") as handle:
    blast_records = list(NCBIXML.parse(handle))

# Check that all five representative sequences are present
print("\nBLASTP results")
print(f"Number of queries: {len(blast_records)}")

for record in blast_records:
    query_id = record.query.split()[0]

    print(f"{query_id}: {record.query_length} aa, "
          f"{len(record.alignments)} hits")

# 5.2.3 Extract BLASTP hits
# Create a list to store the information from each hit
blast_hits = []

for record in blast_records:
    query_id = record.query.split()[0]
    query_length = record.query_length

    for alignment in record.alignments:
        if not alignment.hsps:
            continue

        # Select the HSP with the highest bit score
        hsp = max(alignment.hsps, key=lambda h: h.bits)

        # Use the first description if many are present
        description = alignment.hit_def.split(" >")[0]

        # Extract organism and protein annotation
        # r"\[([^\[\]]+)\] is the regex pattern that matches text enclosed in square breackets without crossing into nested or dejacent brackets
        match = re.search(r"\[([^\]]+)\]$", description)

        organism = match.group(1) if match else "unknown"

        # Strip() removes any leading, and trailing whitespaces
        annotation = re.sub(
            r"\[([^\]]+)\]$", "", description
        ).strip()

        # Calculate identity and query coverage
        identity = hsp.identities / hsp.align_length * 100

        coverage = (
            (hsp.query_end - hsp.query_start + 1)
            / query_length
        ) * 100

        # Save BLAST hit info
        blast_hits.append({
            "query_id": query_id,
            "accession": alignment.accession,
            "annotation": annotation,
            "organism": organism,
            "query_length": query_length,
            "subject_length": alignment.length,
            "percent_identity": round(identity, 2),
            "query_coverage": round(coverage, 2),
            "e_value": hsp.expect,
            "bit_score": hsp.bits
        })

# 5.2.4 Export BLASTP hits
hits_df = pd.DataFrame(blast_hits)

hits_df.to_csv(
    base_dir / "blastp_hits_summary.csv",
    index=False
)

print(f"\nTotal hits extracted: {len(hits_df)}")

# 5.3 Protein identification
best_hits = hits_df.sort_values(
    by=["bit_score", "percent_identity", "query_coverage"],
    ascending=False
).groupby("query_id").head(1)

# Export the best hit for each query
best_hits.to_csv(
    base_dir / "protein_identification_summary.csv",
    index=False
)

print("\nProtein identification summary")
print(best_hits.to_string(index=False))

# Check the consistency of the protein annotations
print("\nProtein annotation consistency")

for query_id, group in hits_df.groupby("query_id"):
    annotations = group["annotation"].str.lower()
    is_beta = annotations.str.contains(
        "rna polymerase subunit beta",
        regex=False,
        na=False
    )

    is_beta_prime = annotations.str.contains(
        r"beta[\s-]*prime|beta['′]",
        regex=True,
        na=False
    )

    rpob_hits = (is_beta & ~is_beta_prime).sum()

    total = len(group)
    percentage = rpob_hits / total * 100
    print(f"{query_id}: {rpob_hits}/{total} "
          f"RpoB hits ({percentage:.2f}%)")

print("\nProtein identification completed.")

# 5.4 Reference sequence selection
# 5.4.1 Filter reference candidates
# Keep hits with high coverage and significant similarity to compare nearly full length protein sequences
candidates = hits_df[hits_df["query_coverage"] >= 95]
candidates = candidates[candidates["e_value"] <= 0.00001]

# Exclude proteins annotated as partial to reduce missing regions in the multiple sequence aigments
candidates = candidates[
    ~candidates["annotation"].str.contains(
        "partial", case=False, na=False
    )
]

# Rank candidates by bit score to review the strongest hit first
# [True, False] because we want two different order directions
candidates = candidates.sort_values(
    by=["query_id", "bit_score"],
    ascending=[True, False]
)

# Save the filtered results for manual reference selection
candidates.to_csv(
    base_dir / "reference_candidates.csv",
    index=False
)

print("\nReference candidates")
print("Total candidates:", len(candidates))

for query_id, group in candidates.groupby("query_id"):
    print(f"{query_id}: {len(group)} candidates")

# 5.4.2 Select reference sequences
# Select four references for each representative sequence based on sequence similarity and taxonomic diversity
selected_accessions = {
    "outlet_02_seq053": [
        "WP_013582405",
        "WP_251868742",
        "WP_214375740",
        "WP_415694640"
    ],
    "outlet_02_seq077": [
        "WP_000918667",
        "WP_327759653",
        "WP_031787941",
        "WP_339302315"
    ],
    "outlet_05_seq033": [
        "WP_012751038",
        "WP_184169854",
        "WP_067188465",
        "WP_345360685"
    ],
    "outlet_05_seq074": [
        "WP_096163301",
        "WP_114328543",
        "WP_193116781",
        "WP_058235310"
    ],
    "outlet_08_seq092": [
        "WP_003641246",
        "WP_058011659",
        "WP_033609627",
        "WP_152537314"
    ]
}

# Create an empty list to store the selected references
selected_references = []
# Extract the BLASTP results for each selected accession

for query_id in selected_accessions:
    for accession in selected_accessions[query_id]:
        reference = candidates[
            (candidates["query_id"] == query_id) &
            (candidates["accession"] == accession)
        ]

        selected_references.append(reference)

# Combine the selected references into one DataFrame

references_df = pd.concat(
    selected_references,
    ignore_index=True
)

# Save the selected referenec sequences' information
references_df.to_csv(
    base_dir / "selected_references.csv",
    index=False
)

# Print a summary of the selected references
print("\nSelected reference sequences")

for query_id, group in references_df.groupby("query_id"):
    print(f"{query_id}: {len(group)} references")

print("Total references:", len(references_df))
print("Reference selection completed.")

# 5.6 Extract reference protein sequences
# Save the selected accession numbers using NCBI Batch Entrez

accessions = references_df["accession"]
accessions.to_csv(
    base_dir / "reference_accessions.txt",
    index=False,
    header=False
)

print("\nReference accession list saved.")
print("Total accessions:", len(accessions))

# 5.6.4 Validate downloaded reference sequences
# Read the downloaded protein sequences
reference_records = list(
    SeqIO.parse(base_dir / "reference_proteins.fasta", "fasta")
)

print("\nDownloaded reference proteins")
print("Total sequence:", len(reference_records))

# Store the downloaded accession numbers
downloaded_accessions = []

for record in reference_records:
    accession = record.id.split(".")[0]
    downloaded_accessions.append(accession)

    print(f"{record.id}: {len(record.seq)} aa")

# Check that all selected references were downloaded
print("\nReference sequence validation")

expected_accessions = list(references_df["accession"])

for accession in expected_accessions:
    if accession not in downloaded_accessions:
        print("Missing reference:", accession)

if sorted(downloaded_accessions) == sorted(expected_accessions):
    print("All selected reference accessions match.")
else:
    print("Reference accession mismatch.")
