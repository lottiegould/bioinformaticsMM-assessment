# bioinformaticsMM-assessment
bioinformatics workflow and analysis for the simulated UK Health Security Agency food poisoning investigation across eight food  outlets

## software dependencies and setup
* **Bash:** bash, mkdir, sed
* **R:** R(4.x) with ape, cluster, ggplot2
* **Python:** python(3.x) with biopython (Bio.SeqIO)
* **External web tools:** multiple sequence alignment tool (MAFFT on pylogeny.fr), phylogenetic tree estimation/rooting tool and viewer (phylogeny.fr and iTOL), and NCBI BLASTP

## reproduction guide
### prepare sequence data (Bash)
* combine and tag FASTA headers with outlet identifier so each sequence retains outlet source
* prepare_data.sh then format_data.sh
* this approach was chosen as it automates file organisation and ensures outlet metadata remains associated with each sequence during subsequent analysis

### distance calculation, PCoA, clustering and representatives (RCode.R)
* input: aligned nucleotide FASTA file - alignment generated via muscle in BASH
* parameters and logic:
  * R was used to investigate genetic relationships between DNA sequences
  * ape package was used to import FASTA alignment and calculate pairwise genetic distances using Jukes-Cantor (JC69) substitution model
  * principal coordinate analysis (PCoA) was performed using cmdscale() to reduce distance matrix into smaller number of dimensions
  * first PCoA plot produced using ggplot2, with points coloured according to original food outlet
    * allowed for visual investigation of whether sequences from same outlet clustered together or whether similar sequences were distributed across multiple outlets 
