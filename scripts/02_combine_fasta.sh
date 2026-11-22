#!/bin/bash
# combine all labelled sequences into one FASTA file as the input for web-based DNA MSA\

cat data/labelled/*.fasta > data/all_sequences.fasta 
 
# check combined file contains all 100 sequences
grep ">" data/all_sequences.fasta | wc -l

# check outlet names were added
grep ">" data/all_sequences.fasta | head