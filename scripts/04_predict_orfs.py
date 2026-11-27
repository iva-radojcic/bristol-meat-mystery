from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
import pandas as pd

# load representative sequences from a FASTA file (aligned, with gaps)
aligned_representatives = list(SeqIO.parse("results/groups/representative_sequences.fasta", "fasta"))

# check all 5 groups are there - count the records in the list 
print("Number of sequences:", len(aligned_representatives))

# remove gaps (replace "-" with "") so ORFs are read along each sequence's real DNA
representatives = []

for record in aligned_representatives:
    ungapped_seq = Seq(str(record.seq).replace("-", ""))    # back to a Seq so it can be translated later
    ungapped_record = SeqRecord(ungapped_seq, id=record.id, name=record.name, description=record.description)   # keep the group ID with its sequence
    representatives.append(ungapped_record)  

# check that removing gaps gives back the original DNA
original_records = list(SeqIO.parse("data/all_sequences.fasta", "fasta"))   # the 100 original sequences, before alignment 
original_sequences = [original.seq for original in original_records]       # take just the sequences (names are different, can't compare)

for ungapped_record in representatives:
    print(ungapped_record.id, "found in original file:", ungapped_record.seq in original_sequences)   # true if the ungapped sequence exactly matches one of the originals  

# check ambiguous bases (they would become X in the protein)
ambiguous_bases = set("NRYSWKMBDHV")  # IUPAC ambiguity codes

for record in representatives:
    num_ambiguous = 0
    for base in record.seq:
        if base in ambiguous_bases:
            num_ambiguous += 1 
    print(f"{record.id}: ambiguous bases = {num_ambiguous}")

# make list to store candidate ORFs
candidate_orfs = []

# translate each representative in all six reading frames 
for record in representatives:
    dna_seq = record.seq   # nucleotide sequence from the FASTA record
    strands = {"forward": dna_seq, "reverse": dna_seq.reverse_complement()}   # forward and reverse strand

    # translate both strands in all three reading frames
    for strand in strands:
        for frame in range(3):
            # translate starting at this frame; keep stop codons (to_stop=False)
            protein = strands[strand][frame:].translate(table=11, to_stop=False)   # table 11 = bacterial genetic code

            # split translation into fragments separated by stop codons ("*")
            fragments = str(protein).split("*")

            # keep fragments that are at least 50aa (150nt of dna) as candidate ORFs
            for fragment in fragments:
                if len(fragment) >= 50:
                    row = {
                        "sequence_id": record.id,
                        "strand": strand,
                        "frame": frame,
                        "length_aa": len(fragment),
                        "percent_of_sequence": round(len(fragment) * 3 / len(dna_seq) * 100, 1),     # convert ORF length to nt and calculate % coverage 
                    }
                    candidate_orfs.append(row)

# make a table of candidate ORFs (longest first for each sequence) and save as CSV
candidate_orfs = pd.DataFrame(candidate_orfs)
candidate_orfs = candidate_orfs.sort_values(["sequence_id", "length_aa"], ascending=[True, False])
print("Number of candidate ORFs:", len(candidate_orfs))
candidate_orfs.to_csv("results/orfs/candidate_orfs.csv", index=False)

# bacterial start and stop codons (most common)
start_codons = ["ATG", "GTG", "TTG"]
stop_codons = ["TAA", "TAG", "TGA"]

# make list to store selected ORF for each representative
selected_orfs = []

# make list to store predicted proteins
predicted_proteins = [] 

# get the longest (selected) and second longest candidate for each representative 
for record in representatives:
    candidates = candidate_orfs[candidate_orfs["sequence_id"] == record.id]
    selected = candidates.iloc[0]
    next_longest = candidates.iloc[1]

    # fetch selected ORFs sequence using the strand and frame info
    strands = {"forward": record.seq, "reverse": record.seq.reverse_complement()}
    selected_seq = strands[selected["strand"]][selected["frame"]:]
    protein = str(selected_seq.translate(table=11, to_stop=False))
    orf_protein = max(protein.split("*"), key=len)

    # find ORF start and end, read first and last codons
    orf_start = protein.find(orf_protein) * 3            # protein position x 3 = DNA position 
    orf_end = orf_start + len(orf_protein) * 3
    first_codon = str(selected_seq[orf_start:orf_start + 3])
    last_codon = str(selected_seq[orf_end:orf_end + 3])

    # keep the codons only if they are start/stop codons (complete in 5' and 3')
    if first_codon in start_codons:
        start_codon = first_codon
    else:
        start_codon = "none"

    if last_codon in stop_codons:
        stop_codon = last_codon
    else:
        stop_codon = "none"

    row = {
        "sequence_id": record.id,
        "strand": selected["strand"],
        "frame": selected["frame"],
        "length_aa": selected["length_aa"],
        "percent_of_sequence": selected["percent_of_sequence"],
        "start_codon": start_codon,
        "stop_codon": stop_codon,
        "next_longest_length_aa": next_longest["length_aa"],
        "next_longest_percent": next_longest["percent_of_sequence"],
    }
    selected_orfs.append(row)
    
    # translate selected ORFs (start to stop codon) into its predicted proteins
    orf_dna = selected_seq[orf_start:orf_end + 3]
    predicted_protein = orf_dna.translate(table=11, cds=True)
    protein_record = SeqRecord(predicted_protein, id=record.id, description="predicted protein")
    predicted_proteins.append(protein_record)

# make a table of the selected ORFs and save as CSV
selected_orfs = pd.DataFrame(selected_orfs) 
print(selected_orfs)
selected_orfs.to_csv("results/orfs/selected_orfs.csv", index=False)

# save predicted proteins as FASTA for BLASTP
SeqIO.write(predicted_proteins, "results/orfs/predicted_proteins.fasta", "fasta")

# check each protein starts with M and has the expected length 
for protein_record in predicted_proteins:
    print(protein_record.id, len(protein_record.seq), "aa, starts with", protein_record.seq[0])