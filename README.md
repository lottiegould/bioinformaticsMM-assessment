# bioinformaticsMM-assessment
bioinformatics workflow and analysis for the simulated UK Health Security Agency food poisoning investigation across eight food  outlets

## software dependencies and setup
* **Bash:** bash, mkdir, sed
* **R:** R(4.x) with ape, cluster, ggplot2
* **Python:** python(3.x) with biopython (Bio.SeqIO)
* **External web tools:** multiple sequence alignment tool (MAFFT on phylogeny.fr), phylogenetic tree estimation/rooting tool and viewer (phylogeny.fr and iTOL), and NCBI BLASTP

## reproduction guide
### run order
```bash
bash prepare_data.sh
bash format_data.sh
Rscript RCode.R
python PythonCode.py
```

### prepare sequence data (Bash)
* combine and tag FASTA headers with outlet identifier so each sequence retains outlet source
* prepare_data.sh then format_data.sh
* this approach was chosen as it automates file organisation and ensures outlet metadata remains associated with each sequence during subsequent analysis

### distance calculation, PCoA, clustering and representatives (RCode.R)
* input: aligned nucleotide FASTA file - alignment generated via muscle in BASH as initial nucleotide alignment for distance/PCoA analysis
* parameters and logic:
  * R was used to investigate genetic relationships between DNA sequences
  * ape package was used to import FASTA alignment and calculate pairwise genetic distances using Jukes-Cantor (JC69) substitution model
  * principal coordinate analysis (PCoA) was performed using cmdscale() to reduce distance matrix into smaller number of dimensions
  * first PCoA plot produced using ggplot2, with points coloured according to original food outlet
    * allowed for visual investigation of whether sequences from same outlet clustered together or whether similar sequences were distributed across multiple outlets

### k-means clustering and silhouette analysis (RCode.R)
* k-means clustering was applied to the first ten PCoA coordinates to identify distinct sequence groups
* number of clusters was investigated using silhouette analysis
 * values of k between 2-8 were tested, with 25 random starts (nstart=25) for each clustering solution
* mean silhouette width was calculated for each value of k
 * solution with highest mean silhouette width was selected as the initial candidate for optimal k
* second PCoA plot was generated, colouring sequences according to inferred cluster
* relationship between clusters and food outlets was investigated using contingency table

### representative sequence selection (RCode.R)
* one representative sequence was selected from each inferred cluster
* representative was defined as the sequence closest to its cluster centroid in the ten dimensional PCoA space
 * Euclidean distances from each sequence to its cluster centroid were calculated, and the sequence with the smallest distance was selected
* this approach was chosen as it identifies a sequence that is centrally positioned within its cluster and is therefore a relative representative of the groups overall genetic variation

### ORF prediction and protein translation
* python and biopython were used to identify plausible ORFs in the representative DNA sequences
* script PythonCode.py examines both forward and reverse complement strands and considers three reading frames on each strand
* each sequence is translated, and candidate protein sequences beginning with methionine (M) are identified
 * longest candidate is selected and saved as a predicted protein sequence in FASTA format
* this approach was used to identify potential protein-coding regions without requiring prior knowledge of the encoded protein

### protein identification using BLASTP
* predicted protein sequences were submitted to BLASTP to identify homologous proteins in reference databases
* BLASTP results were examined using sequence identity, query coverage, E-value, protein annotation, and taxonomy
* Four reference sequences were selected for each representative sequence, aiming to include closely related sequences and broader taxonomic representation
* appropriate outgroup was also selected to provide reference for rooting phylogenetic tree

### multiple sequence alignment and phylogenetic analysis
* representative protein sequences, selected references, and outgroup were combined into FASTA file
* multiple sequence alignment was performed using MAFFT on phylogeny.fr
* resulting alignment was used to estimate a phylogenetic tree using clipkit and bioNJ on phylogeny.fr, where it was rooted and viewed on iTOL

## manual steps
* **BLASTP searches:** database: non-redundant protein sequences (nr), algorithm: blastp, max target sequences: 500 
* **Reference and outgroup selection:** four references per group, high query cover and percentage identity, low E-value
* **Visual and manual checks:** manual header checks and organisation to make tree labels clearer, re-rooted tree using outgroup

## methodological reflection and rationale
* JC69 was used to calculate pairwise nucleotide distances as it provides a straightforward evolutionary distance measure that accounts for multiple substitutions
 * however, it assumes equal substitution rates and equal nucleotide frequencies, which may not accurately reflect all bacterial sequence evolution
* representative sequences were selected based on proximity to cluster centroids rather than randomly
 * provides a central example of each group but does not capture all within-group genetic variation
* ORF prediction method searches for methionine-initiated reading frames and selects the longest candidate
 * this is a simplified approach and may incorrectly identify ORFs, particularly if sequences are incomplete or contain unusual genetic features - predicted proteins should be interpreted alongside BLASTP evidence
* BLASTP similarity and phylogenetic relationships provide evidence for protein identity and taxonomic classification
  * however, sequence similarity alone does not establish the presence of a pathogenic organism or prove that a particular food outlet caused an outbreak
