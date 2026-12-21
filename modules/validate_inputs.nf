// 1a. Check one species' site and snoRNA tables against the rRNA sequences and the +5 rule,
//     and write them in the standard format. Data errors go to rejected.tsv; guide problems are
//     only flagged (guide_check column). Stops the pipeline if a table cannot be used.
process VALIDATE_INPUTS {
    tag "${meta.id}"

    input:
    tuple val(meta), path(sites), path(snornas)
    tuple val(rrnas), path(fastas)

    output:
    path "${meta.id}.sites.tsv",    emit: sites
    path "${meta.id}.snornas.tsv",  emit: snornas
    path "${meta.id}.rejected.tsv", emit: rejected
    path "${meta.id}.summary.tsv",  emit: summary

    script:
    def files = fastas instanceof List ? fastas : [fastas]
    def rrna_args = [rrnas, files].transpose().collect { name, fasta -> "${name}=${fasta}" }.join(' ')
    """
    validate_inputs.py \\
        --species ${meta.id} \\
        --sites ${sites} \\
        --snornas ${snornas} \\
        --rrna ${rrna_args} \\
        --out-prefix ${meta.id}
    """

    stub:
    """
    touch ${meta.id}.sites.tsv ${meta.id}.snornas.tsv ${meta.id}.rejected.tsv
    printf 'species\\n${meta.id}\\n' > ${meta.id}.summary.tsv
    """
}

// 1b. Make and draw a tree of the species in the species sheet, from NCBI Taxonomy (needs internet),
//     and give each species a clade (the sheet's optional clade column, else from NCBI).
process SPECIES_TREE {
    input:
    path species_sheet

    output:
    path "species_tree.nwk", emit: tree
    path "species_tree.svg", emit: figure
    path "species_tree_clades.tsv", emit: clades

    script:
    """
    species_tree.py \\
        --species ${species_sheet} \\
        --out-prefix species_tree
    """

    stub:
    """
    touch species_tree.nwk species_tree.svg
    printf 'species\\tclade\\tclade_source\\n' > species_tree_clades.tsv
    """
}
