# pangenome-mapping

**pangenome metagenomics mapping workflow**

This repository contains the Nextflow and Python scripts that were used for data analysis in "*The proximal digestive tract microbiome of gluten sensitive individuals: strain-level comparative analyses of oral and duodenal microbiome*".

The folder “test_input” contains example input files. To run the workflow with this data, do:

`nextflow run run_pangenome.nf -profile test`

  
**Input files:**

-   Paired-end Illumina sequencing data
-   Genomes of reference bacteria (in gff3 and genbank format)
-   Orthology matrix (ortgologous groups in rows, genomes in columns, right-most column containing function description)
-   Per-orthologous group multiple sequence alignments in fasta format
-   A tab-delimited table providing genome name and taxon

Examples of all these files are provided in the folder test_input/
 

**Dependencies:**

-   Netxflow with DSL1 support (e.g., v22.10.1) (<https://www.nextflow.io/>)
-   Bowtie2 (<https://bowtie-bio.sourceforge.net/bowtie2/index.shtml>)
-   featureCounts (<https://subread.sourceforge.net/featureCounts.html>)
-   Python3 (<https://www.python.org/>)
    -   openpyxl
    -   BioPython
