#!/bin/bash 
# copy FASTA files into data/labelled, adding outlet to headers

cd data/raw 
for outlet_folder in *; do
    for fasta_file in $outlet_folder/*; do
        sed "s/>/>${outlet_folder}_/" $fasta_file > ../labelled/$(basename $fasta_file)
    done
done


