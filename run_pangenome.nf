genbank_ch = Channel.fromPath("${params.seq_path}/*.gbk")
gff_ch = Channel.fromPath("${params.seq_path}/*.gff")
sample_ch = Channel.fromFilePairs("${params.reads}" + "/*_{1,2}.fastq")
species_ch = Channel.fromPath("${params.species_names}")
orthology_matrix_ch = Channel.fromPath("${params.OG_matrix}")
norm_ch = Channel.fromPath("${params.OG_matrix}")
OGs_fnn_ch = Channel.fromPath("${params.OG_fnn}")


params.results = "results"

log.info "HMI Pangenome Mapping workflow "
log.info "====================================="
log.info "job id                 : $workflow.runName"
log.info "results folder         : ${params.results}"
log.info "reads                  : ${params.reads}"
log.info "seq_path               : ${params.seq_path}"
log.info "species_names          : ${params.species_names}"
log.info "====================================="
log.info "\n"

process convert_gbk2fna {
    // get whole-genome nucleotide fasta files
    input:
    file infile from genbank_ch

    output:
    file("*.fna") into output_fna_ch
    
    script:
    """
    $PWD/genbank2fna.py -i ${infile}
    """
}

process combine_fnas_bowtie_build {
    // build bowtie2 database
    input:
    file infile from output_fna_ch.collect()

    output:
    file("allreferences.fna*") into bowtie_db_ch
 
    script:
    """
    cat *.fna > allreferences.fna
    bowtie2-build allreferences.fna allreferences.fna
    """
}


process combine_gff {
    // combine per-genome gff files
    input:
    file infile from gff_ch.collect()

    output:
    file("combined.gff") into prokka_combinedgff_ch

    script:
    """
    cat *.gff > combined.gff
    """
}


process mapping {
    // map reads against genomes
    input:
    tuple sample_id, file(reads_file) from sample_ch
    file bowtie_infile from bowtie_db_ch.collect()

    output:
    file("bam/${sample_id}.bam") into bam_ch

    script:
    """
    mkdir bam
    bowtie2 --very-sensitive --mm -q -x allreferences.fna -1 ${reads_file[0]} -2 ${reads_file[1]} -p 8 | samtools view -b - > bam/${sample_id}.bam
    """
}

process feature_counting {
    // run featurecounts
    publishDir "${params.results}/", mode: 'copy'

    input:
    file infile from prokka_combinedgff_ch
    file bam_file from bam_ch.collect() 
    
    output:
    file("featurecounts.txt") into feature_c_ch
    file("featurecounts.txt")

    script:
    """
    featureCounts -p -O -T 64 -M --fraction -a ${infile} -g ID -t gene -o featurecounts.txt *.bam
    """
}

process collapse_genes_into_OG {
    // go from counts-per-gene to counts-per-OG
    publishDir "${params.results}/", mode: 'copy'
    
    input:
    file infile from orthology_matrix_ch
    file fc_file from feature_c_ch

    output:
    file ("featurecounts_per_OG.txt") into counts_per_OG_ch 

    script:
    """
    $PWD/loci_to_OGs.py ${fc_file} > featurecounts_per_OG.txt
    """
}

process extract_gene_length {
    // get gene lengths from nucleotide fasta
    publishDir "${params.results}/", mode: 'copy'
    
    input:
    path OGs_fnn from OGs_fnn_ch

    output:
    file ("OG_lengths.txt")
    file ("OG_lengths.txt") into OG_lengths_ch

    script:
    """
    $PWD/get_OG_lengths.py ${OGs_fnn} > OG_lengths.txt
    """
}	

process normalisation {
    // normalize the featurecounts data
    publishDir "${params.results}/", mode: 'copy'
    
    input:
    file length_file from OG_lengths_ch
    file fc_file from counts_per_OG_ch
    file species_file from species_ch
    file matrix_file from norm_ch
    
    output:
    file ("normalised_final_table.txt")
    file ("counts.txt") into pie_ch

    script:
    """
    $PWD/merge_OG_and_counts.py -m ${matrix_file} -f ${fc_file} -n ${species_file} -l ${length_file} -c counts.txt -o normalised_final_table.txt
    """
}

process piechart {
    // generate summary pies
    publishDir "${params.results}/", mode: 'copy'
    
    input:
    file pie_file from pie_ch
    
    output:
    file ("piechart.xlsx")

    script:
    """
    $PWD/counts_to_piechart.py -i ${pie_file} -o piechart.xlsx 
    """
} 
