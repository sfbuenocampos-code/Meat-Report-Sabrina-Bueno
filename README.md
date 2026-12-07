# Meat-Report-Sabrina-BuenoMeat Report — bacterial RpoB sequence analysis
-------- PLEASE VIEW IN CODE MODE -------- 
Declaration of AI Use
Generative AI (ChatGPT, OpenAI) was used as a supporting tool throughout this assignment to:
- Clarify and understand the instructions and requirements of the assignment brief.
- Organise the bioinformatics workflow and structure the Bash, Python and R scripts.
- Suggest unfamiliar commands and functions when needed, ensuring that their purpose and functionality were understood before implementation.
- Assist with troubleshooting, debugging and validating computational outputs.
- Support the organisation, formatting and clarity of the README documentation.
- Bioinformatics workflow for five representative nucleotide sequences from food outlets: ORF prediction, protein identification, reference selection, multiple sequence alignment and phylogenetic inference. 

Software
Python - 3.14.6; sequence processing
Biopython / pandas - 1.88 / 3.0.3
NCBI BLASTP / Batch Entrez - Web-based searches and reference retrieval
MAFFT - 7.526; protein alignment
R / ape / phangorn - 4.6.1 / 5.8.1 / 2.12.1

The workflow uses relative paths:
ORF_Analysis/
├── README.md
├── requirements.txt
├── ORF_Analysis.Rproj
├── representative_sequences_wOutletandSeqname.fasta
├── orf_analysis.py
├── predicted_proteins.fasta
├── orf_summary.csv
├── BLAST_analysis/
│   ├── blast_analysis.py
│   ├── blastp_all_results.xml / .csv
│   ├── blastp_hits_summary.csv
│   ├── protein_identification_summary.csv
│   ├── reference_candidates.csv
│   ├── selected_references.csv
│   ├── reference_accessions.txt
│   ├── reference_proteins.fasta
│   └── outgroup.fasta
├── MSA_analysis/
│   ├── prepare_alignment.py
│   ├── evaluate_alignment.py
│   ├── combined_protein.fasta
│   ├── labelled_proteins.fasta
│   ├── aligned_proteins.fasta
│   ├── sequence_gap_summary.csv
│   └── alignment_quality_summary.csv
└── Phylogenetic_analysis/
    ├── phylogenetic_analysis.R
    └── distance matrices, model comparison, trees and bootstrap outputs
Install dependencies in Bash (with Conda available for MAFFT):
python -m pip install -r requirements.txt
conda install -c conda-forge -c bioconda mafft
Install R packages once in the RStudio console:
install.packages(c("ape", "phangorn"))

4. Predict ORFs and translate (Python)
Input: representative_sequences_wOutletandSeqname.fasta, containing the five previously selected representatives.
python orf_analysis.py

By code section and procedure:
4.1 Read representative sequences
4.2 Define bacterial start (ATG, GTG, TTG) and stop codons; translation table 11
4.3 Identify complete ORFs across both strands and all six frames
4.4 Find the longest stop-free fragment as a fallback
4.5 Select the longest complete ORF, or fallback if necessary
4.6 Export translated proteins to predicted_proteins.fasta
4.7 Export ORF information to orf_summary.csv

All five selected ORFs were complete, on the positive strand in frame 1. Candidate counts include overlapping ORFs and are not counts of functional genes.

By Representative, Length (aa) and Candidate ORFs:
outlet_05_seq074 > 1162 aa > 272
outlet_02_seq053 > 1187 aa > 297
outlet_05_seq033 > 1168 aa > 253
outlet_02_seq077 > 1183 aa > 419
outlet_08_seq092 > 1204 aa > 421

5. Investigate bacterial taxa (NCBI and Python)
5.1 BLASTP search (manual)
Upload predicted_proteins.fasta to NCBI BLASTP and use the following settings:

By Parameter and Setting
Database > RefSeq protein (refseq_protein)
Maximum targets > 500 per query
E-value threshold > 0.00001
Word size / matrix > 5 / BLOSUM62
Gap opening / extension > 11 / 1
Composition adjustment > Conditional compositional score matrix adjustment
ow-complexity filter > Disabled

Save the XML and CSV results as BLAST_analysis/blastp_all_results.xml and blastp_all_results.csv in the same directory. Retain the original results because the database changes over time.
5.2 Process BLASTP results
By Code Section and Procedure
5.2.1 > Define input files
5.2.2 > Read and check XML results using NCBIXML
5.2.3 > Extract hit information from the highest-bit-score HSP per hit
5.2.4 > Export blastp_hits_summary.csv

2,500 hits were obtained (500 per representative). Identity is calculated within the selected HSP; query coverage is its query span divided by query length, not combined multi-HSP coverage.

5.3 Protein identification
Rank hits by bit score, identity and coverage. All five best hits had 100% identity, 100% coverage and E-values reported as 0.0. All 2,500 annotations supported RNA polymerase subunit beta (RpoB), excluding beta-prime annotations in the consistency check.
Output: protein_identification_summary.csv.
5.4 Reference sequence selection
5.4.1 Filter reference candidates: retain coverage ≥95%, E-value ≤0.00001 and non-partial annotations. No additional identity threshold was imposed. Retained 2,491/2,500 hits; output: reference_candidates.csv.
5.4.2 Select reference sequences: four homologous RpoB references per representative, balancing similarity and taxonomic breadth. The closest match anchors each group; other species and related genera provide context. All selected E-values were reported as 0.0.

By Representative, Reference taxon, RefSeq accession, Identity (%) and Coverage (%):
outlet_02_seq053 > Bifidobacterium longum > WP_013582405 > 100% > 100%,
outlet_02_seq053 > Bifidobacterium breve > WP_251868742 > 99.49 > 100.0,
outlet_02_seq053 > Bifidobacterium colobi > WP_214375740 > 98.32 > 100.0,
outlet_02_seq053 > Gardnerella vaginalis > WP_415694640 > 90.3 > 99.92,
outlet_02_seq077 > Staphylococcus (multispecies) > WP_000918667 > 100.0 > 100.0,
outlet_02_seq077 > Staphylococcus aureus > WP_327759653 > 99.92 > 100.0,
outlet_02_seq077 > Staphylococcus argenteus > WP_031787941 > 99.75 > 100.0,
outlet_02_seq077 > Staphylococcus sp. FSL W8-0056 > WP_339302315 > 99.92 > 100.0,
outlet_05_seq033 > Micrococcus luteus > WP_012751038 > 100.0 > 100.0,
outlet_05_seq033 > Micrococcus endophyticus > WP_184169854 > 97.6 > 100.0,
outlet_05_seq033 > Micrococcus lylae > WP_067188465 > 94.18 > 100.0,
outlet_05_seq033 > Citricoccus nitrophenolicus > WP_345360685 > 90.71 > 100.0,
outlet_05_seq074 > Brachybacterium (multispecies) > WP_096163301 > 100.0 > 100.0,
outlet_05_seq074 > Brachybacterium alimentarium > WP_114328543 > 99.91 > 100.0,
outlet_05_seq074 > Brachybacterium tyrofermentans > WP_193116781 > 95.18 > 100.0,
outlet_05_seq074 > Devriesea agamarum > WP_058235310 > 88.04 > 100.0,
outlet_08_seq092 > Lactiplantibacillus (multispecies) > WP_003641246 > 100.0 > 100.0,
outlet_08_seq092 > Lactiplantibacillus plantarum > WP_058011659 > 99.92 > 100.0,
outlet_08_seq092 > Lactiplantibacillus paraplantarum > WP_033609627 > 99.83 > 100.0,
outlet_08_seq092 > Liquorilactobacillus sucicola > WP_152537314 > 88.47 > 99.34.

The related genera Gardnerella, Citricoccus, Devriesea and Liquorilactobacillus broaden the respective family-level comparisons. The Staphylococcus group is restricted to closely related taxa available in the candidate set. Multispecies records are not assigned to a single species. Output: selected_references.csv.

5.5 Outgroup selection
Escherichia coli K-12 MG1655 RpoB (NP_418414.1), 1,342 aa, was selected because Pseudomonadota is external to the ingroup phyla Bacillota and Actinomycetota. It is a homologous, characterised protein, although its divergence may introduce alignment uncertainty. Download as BLAST_analysis/outgroup.fasta.

5.6 Extract reference protein sequences
Run the BLAST script after saving the XML. On a first run, execute through the accession export before the downloaded-sequence validation section (5.6.4), since the reference FASTA is not yet available.
python BLAST_analysis/blast_analysis.py
Use the generated reference_accessions.txt in NCBI Batch Entrez (Protein database), retrieve the records and download FASTA as BLAST_analysis/reference_proteins.fasta. Then run the complete script.

5.6.4 Validate downloaded reference sequences: compare accession lists after temporarily removing version suffixes. All 20 accessions matched; protein lengths ranged from 1,159 to 1,204 aa.

6. Multiple sequence alignment (Python and Bash)
6.1 Combine protein sequences
Combine five representatives, 20 references and one outgroup into combined_protein.fasta. Retain all 26 records (21 distinct protein sequences), including five identical representative/reference pairs.
6.2 Prepare informative sequence labels
Preserve outlet IDs, combine reference organism names with accessions and label the outgroup OUTGROUP_Escherichia_coli_NP_418414.1. Output: labelled_proteins.fasta.
python MSA_analysis/prepare_alignment.py
6.3 Perform multiple sequence alignment
MAFFT L-INS-i was selected for this small homologous protein dataset with differing sequence lengths. It uses local pairwise alignment and iterative refinement.
mafft --localpair --maxiterate 1000 --amino MSA_analysis/labelled_proteins.fasta > MSA_analysis/aligned_proteins.fasta
6.4 Evaluate alignment quality
python MSA_analysis/evaluate_alignment.py

By Code section and Procedure
6.4.1 > Read alignment: 26 sequences × 1,565 positions,
6.4.2 > Validate IDs and ungapped sequences: all 26 preserved,
6.4.3 > Calculate gaps: 9,828/40,690 cells (24.15%),
6.4.4 > Classify alignment columns: 406 conserved, 634 variable gap-free, 525 gap-containing,
6.4.5 > Export sequence_gap_summary.csv and alignment_quality_summary.csv.

There were 1,040 gap-free positions (66.45%). The full alignment was retained; gap-containing regions may introduce uncertainty and variable positions are not necessarily phylogenetically informative.

7. Phylogenetic tree estimation (R)
Open ORF_Analysis.Rproj in RStudio and run Phylogenetic_analysis/phylogenetic_analysis.R in order. Alternatively, from the project directory:
Rscript Phylogenetic_analysis/phylogenetic_analysis.R
The numbering below follows the recorded workflow headings; some early R headings reuse numbers later in the workflow. The section names distinguish these operations.
7.1–7.5 Prepare and validate the alignment
   
By recorded heading and Procedure
7.1 > Load ape and phangorn; verify versions,
7.2 > Import aligned_proteins.fasta with read.phyDat(type = "AA"),
7.3 > Validate 26 sequences, 1,565 positions, 880 distinct patterns,
7.4 > Clean representative IDs without modifying FASTA sequences,
7.5 > Verify outgroup membership and unique IDs.

7.6 Calculate pairwise evolutionary distances
By Section and Procedure
7.6.1 > Calculate LG distances with dist.ml(),
7.6.2 > Validate symmetric 26 × 26 matrix; 325 unique comparisons,
7.6.3 > Inspect distances: range 0–0.7580, mean 0.4654; five zero pairs,
7.6.4 > Export evolutionary_distance_matrix.csv.

Neighbour Joining tree (recorded as 7.4.1–7.4.4)
Construct with nj() using LG distances; validate 26 tips and 24 internal nodes, inspect six small negative branches, visualise and export nj_tree.nwk and nj_tree.pdf. Preserve the original NJ tree as the starting topology.

Maximum Likelihood inference (recorded as 7.5.1–7.5.5)
By Section and Procedure
7.5.1 > Copy NJ tree; replace non-positive starting branches with 0.000001,
7.5.2 > Create initial likelihood object with pml(),
7.5.3 > Optimise LG with optim.pml() and NNI,
7.5.4 > Optimise WAG using the same settings,
7.5.5 > Optimise JTT using the same settings.

Random seed: 12345. No NNI moves were accepted; local optimisation does not guarantee a global optimum.

7.6 Compare evolutionary models using AIC
By Section and Procedure
7.6.1 > Calculate AIC,
7.6.2 > Create model comparison table,
7.6.3 > Calculate delta AIC,
7.6.4 > Select the lowest-AIC model,
7.6.5 > Export and check model_comparision.csv.

By Model, Log-likelihood, AIC & Delta AIC
LG > -15356.98 > 30811.95 > 26.16704,
WAG > -15343.89 > 30785.78 > 0,
JTT > -15460.51 > 31019.02 > 233.23567.

WAG was preferred among the three models tested (49 parameters each). Gamma rate heterogeneity and invariant-site models were not evaluated.

7.7 Root the selected tree using the outgroup
By Section and Procedure
7.7.1 > Extract fit_WAG$tree,
7.7.2 > Root with E. coli using root(resolve.root = TRUE),
7.7.3 > Validate topology, tip IDs and pairwise tree distances,
7.7.4 > Visualise rooted phylogram,
7.7.5 > Export rooted_ml_tree.nwk and rooted_ml_tree.pdf.

The rooted tree retained 26 tips, 25 internal nodes, no negative branches and 11 zero-length branches.

7.8 Assess phylogenetic support using bootstrapping
By Section and Procedure
7.8.1 > Prepare WAG fit and seed 12345, 
7.8.2 > Generate 1,000 replicates with bootstrap.pml(optNni = TRUE), 
7.8.3 > Validate replicate tip IDs, branch lengths and saved trees, 
7.8.4 > Calculate Felsenstein bootstrap proportions (FBP) using plotBS(),
7.8.5 > Summarise support and investigate missing values,
7.8.6 > Export bootstrap_trees.rds, bootstrap_support.csv, missing_bootstrap_support.csv, ml_bootstrap_tree.rds.

7.9 Visualise and annotate the final tree
Root the supported tree with edgelabel = TRUE, validate topology and distances, and compare support before and after rooting. Recalculation using plotBS(method = "FBP", tol = 1e-06) confirmed the retained support values. The arbitrary unrooted base-node label is excluded from branch-support summaries.

By Recorded section and Procedure
7.9.1–7.9.2 > Root and validate supported tree,
7.9.3 > Recalculate and compare bootstrap support,
7.9.4–7.9.6 > Prepare final tree, display labels and validate unique IDs,
7.9.7 > Visualise final phylogram,
7.9.8 > Add support percentages, legend and scale bar,
Export and validation > Save final PDF, Newick and R object; verify files after export.

The final figure uses blue representative labels, black reference labels, a red outgroup, dark-green bootstrap percentages and a scale of 0.1 expected amino acid substitutions per site.
Of the 23 nontrivial internal splits, 19 have reported support (14 at 100%, 18 at ≥70%, range 67.8–100%); four lack reported support and are associated with near-zero branches. Missing support is not equivalent to zero support.
Expected final exports (check that each exists before submission): final_phylogenetic_tree.pdf, final_phylogenetic_tree.nwk, final_phylogenetic_tree.rds.

Taxonomic interpretation and limitations
By Outlet, Representative, RpoB-supported affiliation
02 > outlet_02_seq053 > Bifidobacterium longum match,
02 > outlet_02_seq077 > Staphylococcus,
05 > outlet_05_seq033 > Micrococcus luteus match,
05 > outlet_05_seq074 > Brachybacterium,
08 > outlet_08_seq092 > Lactiplantibacillus.

The tree agrees with the BLASTP affiliations and separates the sampled Bacillota and Actinomycetota groups. RpoB is a single protein marker; identical sequences and short branches limit species-level resolution. The selected representatives do not establish bacterial abundance, viability, contamination sources or food safety. Interpretation of outlet-specific conditions requires the original sampling metadata.

Resources
- Biopython, pandas, Python
- NCBI BLAST, Batch Entrez
- MAFFT, ape, phangorn
- Course practicals: Week 5 (phylogenetic inference), Week 7 (Python Essentials), Week 8 (Python for Bioinformaticians).






























