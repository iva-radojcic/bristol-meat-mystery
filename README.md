# Bristol Bacteria Meat Mystery: Bioinformatics Pipeline Analysis

This project analyses 100 bacterial DNA sequences from a simulated food-poisoning outbreak in Bristol. Bacteria were isolated from meat samples at eight food outlets, and an unannotated protein-coding region was sequenced from each isolate. The pipeline groups the sequences, identifies the encoded protein and bacterial taxa, and relates each group to the outlets where it was found, using Bash, R, Python, BLASTP, multiple sequence alignment and phylogenetics. Results are discussed in the accompanying report.

## Data

The 100 quality-trimmed FASTA sequences in `data/raw/` were provided by the University of Bristol for this simulated exercise. Reference protein sequences were downloaded from NCBI Protein on 14 Nov 2026, and their accessions are listed in step 5.

## Requirements

I ran everything on macOS 27.0.1 (Apple silicon) with:

- Bash 3.2.57
- R 4.4.2 with ape 5.8.1, cluster 2.1.8.2, ggplot2 4.0.2, patchwork 1.3.2, RColorBrewer 1.1.3, phangorn 2.12.1 and treesurgeon 0.1.0
- Python 3.12.4 with Biopython 1.88 and pandas 2.2.2
- Web tools: Phylogeny.fr v2.0 (MAFFT v7.526, ClipKIT v2.11.4), NCBI BLASTP, NCBI Protein

To install the R packages: 

```r
install.packages(c("ape", "cluster", "ggplot2", "patchwork", "RColorBrewer", "phangorn", "remotes"))
remotes::install_github("evo-palaeo/treesurgeon")
```

And the Python packages:

```sh
pip install biopython==1.88 pandas==2.2.2
```

## Project structure

- `data/raw/` - original FASTA files in eight outlet folders
- `data/labelled/` - copies with outlet names added to the headers
- `data/` - combined and aligned DNA sequences, and the MAFFT log
- `scripts/` - scripts 01 to 06, run in order
- `results/` - script outputs: sequence groups (`groups/`), ORFs and predicted proteins (`orfs/`), BLAST hit tables and reference proteins (`blast/`), protein alignments (`alignment/`) and figures (`figures/`)

## Running the analysis

Clone the repository and run every command from its root, as the scripts use paths relative to it.

```sh
git clone https://github.com/iva-radojcic/bristol-meat-mystery.git
cd bristol-meat-mystery
```

Most of the pipeline is scripted. Steps 2, 5 and 6 use web tools, so they are written out as manual steps below.

### 1. Data preparation

```sh
mkdir -p data/labelled results/orfs results/blast results/alignment
bash scripts/01_label_sequences.sh
bash scripts/02_combine_fasta.sh
```

The first command makes all the folders the pipeline needs. The scripts then add the outlet name to each FASTA header (so `>seq013` becomes `>outlet_01_seq013`) and combine all the files into one. Script 02 prints the number of sequences, which should be 100, and the first 10 headers so you can check the outlet names were added. 

Outputs:
- `data/labelled/`: copies of the FASTA files with outlet names in the headers
- `data/all_sequences.fasta`: all 100 labelled sequences in one file

### 2. DNA alignment (manual)

Upload `data/all_sequences.fasta` to [Phylogeny.fr](http://www.phylogeny.fr) in One Click mode with default settings. From the results, download the MAFFT alignment as `data/all_sequences_aligned.fasta` and the log as `data/mafft.log`. Only the untrimmed MAFFT alignment was used, not the rest of the One Click output.

### 3. Sequence groups and representatives

```sh
Rscript scripts/03_identify_sequence_groups.R
```

This script calculates JC69 distances between the aligned sequences (gap sites removed) and runs a PCoA with 10 axes. It then clusters the PCoA coordinates with k-means for k = 2 to 10 (`nstart = 25`, `set.seed(711)`) and chooses the number of groups by mean silhouette width, calculated from Euclidean distances between the coordinates. Each group is represented by its medoid: the sequence with the smallest total JC69 distance to the rest of its group.

Outputs:
- `results/groups/outlet_group_table.csv`: number of sequences from each outlet in each group, with totals
- `results/groups/representative_sequences.fasta`: one representative sequence per group (still aligned) named `ID_groupN` (e.g. `outlet_02_seq077_group1`). Script 06 uses these names to colour the tree tips.
- `results/figures/pcoa_by_outlet.png` and `results/figures/pcoa_by_group.png`: PCoA plots coloured by outlet and by group

### 4. ORF prediction and translation

```sh
python scripts/04_predict_orfs.py
```

This script first removes the alignment gaps from the representatives and checks that each one matches its original sequence and has no ambiguous bases. Then, it translates all six reading frames using the bacterial genetic code (NCBI table 11) and keeps every fragment of at least 50 amino acids without an internal stop codon as a candidate ORF. The longest candidate is checked for a start (ATG, GTG, TTG) and stop (TAA, TAG, TGA) codon, then translated with `cds=True` so that GTG and TTG starts are read as methionine.

Outputs:
- `results/orfs/candidate_orfs.csv`: all candidate ORFs, with strand, frame, length and percentage of the sequence covered
- `results/orfs/selected_orfs.csv`: selected ORF per representative, with strand, frame, length, percentage of the sequence covered, start and stop codons, and the length and percentage of the next-longest candidate
- `results/orfs/predicted_proteins.fasta`: translated proteins used as BLASTP queries

### 5. BLASTP, references and outgroup (manual, 14 Nov 2026)

This step is done on the NCBI website. NCBI databases are updated regularly, so if you repeat it you may get slightly different hits. The hit tables saved in `results/blast/` are the record of the results I used. Steps 1 to 4 below describe how the references were chosen, but to reproduce the analysis with the same sequences, you only need the download at the end.

**How the references were chosen**

1. Run [BLASTP](https://blast.ncbi.nlm.nih.gov) with `results/orfs/predicted_proteins.fasta` against Swiss-Prot and non-redundant protein sequences (nr), with max target sequences set to 5000 and everything else left at default. Save each result to `results/blast/` (Download All -> Hit Table (csv)).
2. To find the outgroup, repeat the Swiss-Prot search with *Escherichia coli* (taxid:562) in the Organism box.
3. For the group 1 top nr hit (WP_000918667.1), save the Identical Proteins list as `results/blast/WP_000918667.1_identical_proteins.tsv` and count the species with `cut -f 9 <file> | sort | uniq -c | sort -rn`.
4. Choose four references per group from the hits ranked by bit score: the top hit of the assigned species, the top other named species, a lower-identity species of the same genus, and the top named species outside the genus. Each reference needs E = 0.0, at least 95% query coverage, a full-length RpoB annotation and a named species, with Swiss-Prot or RefSeq records preferred. The Organism filter makes these easier to find. The outgroup is *E. coli* Q0TA78.1.

**Downloading the sequences used**

Open the link below on NCBI Protein, select all 21 sequences and download them in GenPept format (Send to -> File). Save the file as `results/blast/reference_proteins_raw.gp`.

```
https://www.ncbi.nlm.nih.gov/protein/A6QEJ4.1,WP_031787941.1,B9DKV0.1,B9E8Q5.1,WP_058011659.1,WP_462921502.1,WP_260210480.1,Q03PU9.1,WP_114328543.1,WP_193116781.1,WP_347040593.1,WP_058235310.1,WP_012751038.1,WP_184169854.1,WP_260060508.1,WP_345360685.1,WP_013582405.1,WP_251868742.1,A1A317.2,WP_415694640.1,Q0TA78.1
```

### 6. Protein alignment

```sh
python scripts/05_prepare_alignment_input.py
```

This script combines the predicted proteins, references and outgroup into one FASTA file and renames each reference as `Genus_species_accession` using its GenPept record.

Then align and trim `results/alignment/alignment_input.fasta` on Phylogeny.fr in A la carte mode (MAFFT, ClipKIT smart-gap, BioNJ, default settings) and save the outputs to `results/alignment/`. The BioNJ tree from this run was only used as a quick check, and the final tree was built in R (step 7). 

Outputs:
- `results/alignment/alignment_input.fasta`: 26 protein sequences for alignment
- `results/alignment/alignment_clean.aln`: trimmed alignment used for the tree

### 7. Phylogeny

```sh
Rscript scripts/06_estimating_phylogenetic_tree.R
```

This script builds a neighbour-joining starting tree from BLOSUM62 distances, then optimises maximum likelihood trees under BLOSUM62, WAG and LG (`optim.pml`, NNI). WAG has the lowest AIC, so the WAG tree is used. It is rooted on *E. coli* Q0TA78.1, and support comes from 100 bootstrap replicates (`set.seed(2311)`), with only values of at least 0.70 shown.

Note that the bootstrap runs in parallel (`multicore = TRUE`), so support values can differ slightly between runs even with the seed set.

Outputs:
- `results/figures/tree_WAG_rooted.png`: rooted WAG tree with bootstrap support

## Figures and tables

The figures and tables in the report come from these files:

| Report item | File | Produced by |
|---|---|---|
| Figure 1 | `results/figures/pcoa_by_outlet.png` | `03_identify_sequence_groups.R` |
| Figure 2 | `results/figures/pcoa_by_group.png` | `03_identify_sequence_groups.R` |
| Figure 3 | `results/figures/tree_WAG_rooted.png` | `06_estimating_phylogenetic_tree.R` |
| Table 1 | `results/groups/outlet_group_table.csv` | `03_identify_sequence_groups.R` |
| Table 2 | BLASTP hit tables in `results/blast/` | BLASTP (step 5) |

The hit tables only list accessions, so the species names in Table 2 come from each accession's NCBI Protein record.

## Reflection: rationale for tools and methods

- **Tools:** Bash, R and Python were used as specified in the brief. I built the tree in R rather than a web tool so I could compare substitution models by AIC, set a bootstrap seed, and root and colour the tree in one reproducible script. Before protein alignment (step 6), I also wrote a short Python script (script 05) which renames references as `Genus_species_accession`, replacing long and inconsistent NCBI headers, so the tree has clear tip labels.

- **DNA alignment:** Sequences were aligned with MAFFT so that distances are calculated between corresponding positions. By default, `dist.dna` removes every column with a gap in any sequence. To see whether this changed the distances, I also removed gaps only from each pair of sequences being compared. The two sets of distances were almost identical (r = 0.999), so I didn't trim the alignment any further.

- **JC69 distances:** JC69 was used rather than raw distances because it corrects for multiple substitutions and reversals at the same site. JC69 distances aren't fully Euclidean, so the PCoA gave some negative eigenvalues. The variation explained by each axis was calculated from the positive eigenvalues only.

- **Number of groups:** K-means needs k to be set a priori, so I compared k = 2 to 10 by mean silhouette width and used the k with the highest value. This matched the five clusters visible on PCoA axes 1 to 4. Clustering used 10 PCoA axes to capture almost all of the distance information.

- **Representatives:** I used the medoid because it is the most central sequence in its group (Nigro & Fränti, 2023). I also compared its length with the longest sequence in the group, since a truncated representative could be missing its start or stop codon and give lower BLAST query coverage.

- **ORF prediction:** The sequences are unannotated, so their strand and reading frame are unknown, which is why all six frames (3 per strand) were translated. I used the bacterial genetic code (NCBI table 11), which allows GTG and TTG start codons, as these are common in bacteria (Hecht et al., 2017). The longest ORF was accepted only after checking its start and stop codons (complete in both 5' and 3') and comparing it with the next-longest candidate to make sure there was no alternative ORF of similar length.

- **Two BLAST databases:** Swiss-Prot annotations are manually curated (UniProt Consortium, 2025), so I used it to identify the protein. For taxonomic assignment and choosing references I used nr, which covers far more species (Sayers et al., 2025). A 100% match to a MULTISPECIES record means the same sequence is found in several species, so I used the Identical Protein Groups report to check which species also carry the group 1 protein, the potential pathogen.

- **References and outgroup:** Rather than taking the four closest hits, which would all be the same species, I picked references at decreasing identity, including one from outside the genus. This let the tree test whether each group fell within its assigned genus. *E. coli* (kingdom Pseudomonadati) was chosen as the outgroup because it lies outside the kingdom Bacillati, which contains both ingroup phyla (Göker & Oren, 2024). Closer outgroups root trees more reliably, but it is not always clear which lineages are an ingroup's closest relatives (Graham et al., 2002). For this reason I didn't use other Bacillati phyla, as their branching order relative to the ingroups is uncertain, and used *E. coli* despite its longer branch.

- **Trimming and tree:** ClipKIT smart-gap mode removed columns that were mostly gaps (mainly *E. coli* insertions) while keeping the variable columns that separate closely related species. Neighbour-joining builds a tree from pairwise distances without modelling sequence evolution, so I only used it as a starting tree, and the final tree was estimated by maximum likelihood under the AIC-selected model (Schliep, 2011). I considered bootstrap values of 0.70 or above as well supported (Hillis & Bull, 1993).

- **Fixed seeds:** Both random steps use a fixed seed: `set.seed(711)` for k-means and `set.seed(2311)` for the bootstrap.

## References
- Göker, M. & Oren, A. (2024) Valid publication of names of two domains and seven kingdoms of prokaryotes. *International Journal of Systematic and Evolutionary Microbiology* 74, 006242. https://doi.org/10.1099/ijsem.0.006242
- Graham, S.W., Olmstead, R.G. & Barrett, S.C.H. (2002) Rooting phylogenetic trees with distant outgroups: a case study from the commelinoid monocots. *Molecular Biology and Evolution* 19, 1769–1781. https://doi.org/10.1093/oxfordjournals.molbev.a003999
- Hecht, A. et al. (2017) Measurements of translation initiation from all 64 codons in *E. coli*. *Nucleic Acids Research* 45, 3615–3626. https://doi.org/10.1093/nar/gkx070
- Hillis, D.M. & Bull, J.J. (1993) An empirical test of bootstrapping as a method for assessing confidence in phylogenetic analysis. *Systematic Biology* 42, 182–192. https://doi.org/10.1093/sysbio/42.2.182
- Nigro, L. & Fränti, P. (2023) Two medoid-based algorithms for clustering sets. *Algorithms* 16, 349. https://doi.org/10.3390/a16070349
- Sayers, E.W. et al. (2025) Database resources of the National Center for Biotechnology Information in 2025. *Nucleic Acids Research* 53, D20–D29. https://doi.org/10.1093/nar/gkae979
- Schliep, K.P. (2011) phangorn: phylogenetic analysis in R. *Bioinformatics* 27, 592–593. https://doi.org/10.1093/bioinformatics/btq706
- The UniProt Consortium (2025) UniProt: the Universal Protein Knowledgebase in 2025. *Nucleic Acids Research* 53, D609–D617. https://doi.org/10.1093/nar/gkae1010
