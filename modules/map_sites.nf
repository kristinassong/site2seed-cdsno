// 2a. Align one rRNA molecule to its Rfam CM.
//     rRNAs stored as pieces (Euglena 28S fragments, trypanosomatid 28S alpha/beta) are first
//     joined into one record per species; pieces.tsv says where each piece starts.
process ALIGN_RRNA {
    tag "${rrna}"

    input:
    tuple val(rrna), path(fasta), path(cm)

    output:
    path "${rrna}_cmalign.fa", emit: alignment
    path "${rrna}_pieces.tsv", emit: pieces

    script:
    """
    join_rrna_pieces.py \\
        --fasta ${fasta} \\
        --out ${rrna}_joined.fa \\
        --pieces ${rrna}_pieces.tsv

    cmalign --cpu ${task.cpus} --mxsize 8192 --outformat AFA \\
        -o ${rrna}_cmalign.fa \\
        ${cm} ${rrna}_joined.fa
    """

    stub:
    """
    touch ${rrna}_cmalign.fa ${rrna}_pieces.tsv
    """
}

// 2b. Convert each species' Nm positions to rRNA alignment columns. Positions given per piece
//     (e.g. T. brucei 28S_alpha/28S_beta) are converted with the pieces tables from ALIGN_RRNA.
process MAP_SITES {
    input:
    path sites
    path alignments
    path pieces

    output:
    path "site_columns.tsv", emit: site_columns

    script:
    """
    map_sites.py \\
        --sites ${sites} \\
        --alignments ${alignments} \\
        --pieces ${pieces} \\
        --reference ${params.reference} \\
        --out site_columns.tsv
    """

    stub:
    """
    touch site_columns.tsv
    """
}
