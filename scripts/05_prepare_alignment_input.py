# merge predicted proteins, reference sequences, outgroup into one FASTA for alignment

from Bio import SeqIO

# load 5 predicted proteins (translated ORFs) 
records = list(SeqIO.parse("results/orfs/predicted_proteins.fasta", "fasta"))

# load references, rename in the format organism_accession, add to list
for record in SeqIO.parse("results/blast/reference_proteins_raw.gp", "genbank"):
    species = record.annotations["organism"].split()
    record.id = species[0] + "_" + species[1] + "_" + record.id
    records.append(record)

# remove other header text so only name remains
for record in records:
    record.description = ""

# check all sequences are included (should be 26)
print("Total:", len(records))

# save as FASTA as input for alignment 
SeqIO.write(records, "results/alignment/alignment_input.fasta", "fasta")