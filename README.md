# bioinformaticsMM-assessment
bioinformatics workflow and analysis for the simulated UK Health Security Agency food poisoning investigation across eight food  outlets

## software dependencies and setup
**Bash:** bash, mkdir, sed
**R:** R(4.x) with ape, cluster, ggplot2
**Python:** python(3.x) with biopython (Bio.SeqIO)
**External web tools:** multiple sequence alignment tool (MAFFT on pylogeny.fr), phylogenetic tree estimation/rooting tool and viewer (phylogeny.fr and iTOL), and NCBI BLASTP

## reproduction guide
### prepare sequence data (Bash)
* combine and tag FASTA headers with outlet identifier so each sequence retains outlet source
* prepare_data.sh then format_data.sh

### distance calculation, PCoA, clustering and representatives (RCode.R)
* input: aligned nucleotide FASTA file - alignment generated via muscle in BASH
* parameters and logic
  distance model: JC69, 
