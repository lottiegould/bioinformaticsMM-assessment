#!/bin/bash     # shebang

# creating a working directory
mkdir -p working_directory

# going through each outlet folder
for outlet in sequences_by_outlet/outlet_*
do
	# find FASTA files
	for file in "$outlet"/*.fasta
	do
		# add outlet name to each sequence header
		sed "s/^>/$(basename "$outlet")_/" "$file" > "working_directory//$(basename "$outlet")_$(basename "$file")"
	done
done
##
