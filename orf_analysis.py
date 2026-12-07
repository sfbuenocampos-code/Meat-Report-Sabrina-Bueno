# 4. Predict ORFs and translate
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from pathlib import Path
import pandas as pd

# 4.1 Read representative sequences
# Use the script location so the analysis can run on different computers
base_dir = Path(__file__).resolve().parent

input_file = base_dir / "representative_sequences_wOutletandSeqname.fasta"

sequences = list(SeqIO.parse(input_file, "fasta"))

print("Number of representative sequences:", len(sequences))

# 4.2 Define possible bacterial start and stop codons
# Include common bacterial start codons
start_codons = {"ATG", "GTG", "TTG"}
stop_codons = {"TAA", "TAG", "TGA"}

# Use the bacterial genetic code for translation
genetic_code = 11

# 4.3 Identify complete ORFs


def find_orfs(dna_sequence):
    candidates = []

    # Examine both DNA strands to not miss coding sequences
    strands = {
        "+": dna_sequence,
        "-": dna_sequence.reverse_complement()
    }

    for strand_name, strand_seq in strands.items():
        # Examine the three reading frames for every strand
        for frame in range(3):

            for start in range(frame, len(strand_seq) - 2, 3):

                codon = str(strand_seq[start:start + 3])
                if codon not in start_codons:
                    continue

                # Search for the first time in-frame stop codon
                for end in range(start + 3, len(strand_seq) - 2, 3):
                    stop = str(strand_seq[end:end + 3])
                    if stop in stop_codons:
                        orf_dna = strand_seq[start:end + 3]

                        # Translate the complete sequence
                        protein = orf_dna.translate(
                            table=genetic_code,
                            cds=True
                        )

                        candidates.append({
                            "strand": strand_name,
                            "frame": frame + 1,
                            "start": start + 1,
                            "end": end + 3,
                            "dna_length": len(orf_dna),
                            "protein": protein
                        })

                        break

    return candidates

# 4.4 Find the longest stop-free fragment


def find_fallback_orf(dna_sequence):
    best_orf = None
    strands = {
        "+": dna_sequence,
        "-": dna_sequence.reverse_complement()

    }
    for strand_name, strand_seq in strands.items():
        for frame in range(3):

            # Translate the reading frame without stopping at the firststop codon
            translated = strand_seq[frame:].translate(
                table=genetic_code,
                to_stop=False
            )

            # Separate translated fragments at the stop codons
            fragments = str(translated).split("*")
            for fragment in fragments:
                if not fragment:
                    continue

                # Keep the longest frame when no compelt ORF is available
                if best_orf is None or len(fragment) > len(best_orf["protein"]):
                    best_orf = {
                        "strand": strand_name,
                        "frame": frame + 1,
                        "start": None,
                        "end": None,
                        "dna_length": len(fragment) * 3,
                        "protein": Seq(fragment)
                    }
    return best_orf


# 4.5 Select most appropriate ORF for each sequence
aa_sequences = []
orf_results = []

for record in sequences:
    print("\nAnalysing:", record.id)

    dna = record.seq.upper()
    orfs = find_orfs(dna)

    # Prefer complete OFRs because they contain a start and stop codon
    if orfs:
        best_orf = max(orfs, key=lambda x: len(x["protein"]))
        selection_method = "Longest complete ORF"

    else:
        # Retain a potential coding fragment if no complete ORF is found
        best_orf = find_fallback_orf(dna)
        selection_method = "Longest stop-free fragment"

    if best_orf is None:
        print("No suitable ORF found.")
        continue
    protein = best_orf["protein"]

    # Keep the original sequence ID to track each protein
    aa_record = SeqRecord(
        protein,
        id=record.id,
        description=(
            f"strand={best_orf['strand']} "
            f"frame={best_orf['frame']} "
            f"method={selection_method}"
        )
    )

    aa_sequences.append(aa_record)

    # Store ORF information needed to compare the predicted ORFs
    # Count all candidate ORFs, including ORFs sharing a stop codon
    # Candidates are not strictly functional genes
    orf_results.append({
        "sequence_id": record.id,
        "strand": best_orf["strand"],
        "reading_frame": best_orf["frame"],
        "orf_start": best_orf["start"],
        "orf_end": best_orf["end"],
        "dna_length_bp": best_orf["dna_length"],
        "protein_length_aa": len(protein),
        "number_of_candidate_orfs": len(orfs),
        "selection_method": selection_method
    })

    print("Protein length:", len(protein), "aa")
    print("Selection method:", selection_method)

# 4.6 Export translated proteins to FASTA
# Check that every representative sequence has a predicted protein
if len(aa_sequences) != len(sequences):
    raise ValueError("Not all sequences have a predicted protein.")

# Use FASTA because it is compatible with BLASTP
SeqIO.write(
    aa_sequences,
    base_dir / "predicted_proteins.fasta",
    "fasta"
)

print("\nProtein sequences saved:", len(aa_sequences))

# 4.7 Export ORF information to CSV
# Organise the ORF results into a table for easier comparison
orf_df = pd.DataFrame(orf_results)

orf_df.to_csv(
    base_dir / "orf_summary.csv",
    index=False
)

print("\nORF summary")
print(orf_df.to_string(index=False))
print("\nSTEP 4 COMPLETED.")
