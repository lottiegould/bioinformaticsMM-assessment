#!/bin/bash     # shebang

# adding ">" to file headers

for file in *.fasta; do
     sed -i "1s/^/>/" "$file"
done

# testing
