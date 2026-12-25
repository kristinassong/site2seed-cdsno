// 1a. Check one species' site and snoRNA tables against the rRNA sequences and the +5 rule, and write
//     them in the standard format. All rows are kept: problems are flagged in the tables and listed in
//     <species>_flags.tsv, and `usable` is no only for data problems (not for
//     unusual pairing), and those rows are skipped later. Stops the pipeline only if a table
//     cannot be read, or a required column or an rRNA sequence is missing.
process VALIDATE_INPUTS {
    tag "${meta.id}"

    input:
    tuple val(meta), path(sites), path(snornas)
    tuple val(rrnas), path(fastas)

    output:
    path "${meta.id}_modifications.validated.tsv", emit: sites
    tuple val(meta), path("${meta.id}_snoRNA.validated.tsv"), emit: snornas
    path "${meta.id}_flags.tsv", emit: flags
    path "${meta.id}_summary.tsv", emit: summary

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
    touch ${meta.id}_modifications.validated.tsv ${meta.id}_snoRNA.validated.tsv
    printf 'species\\ttable\\tsnorna_id\\tsite\\tcheck\\tdetail\\n' > ${meta.id}_flags.tsv
    printf 'species\\n${meta.id}\\n' > ${meta.id}_summary.tsv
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

// 1c. Optional (--check_coordinates): compare every snoRNA with the sequence at its genome coordinates in
//     NCBI (needs internet; about 3 per second). An earlier coordinates.tsv in the output folder is reused,
//     so only new or changed snoRNAs are looked up. Runs after SPECIES_TREE, which also uses NCBI.
process CHECK_COORDINATES {
    input:
    path snornas
    path previous, stageAs: 'previous.tsv'
    path tree

    output:
    path "coordinates.tsv", emit: coordinates

    script:
    def earlier = previous ? "--previous ${previous}" : ''
    """
    check_coordinates.py \\
        --snornas ${snornas} \\
        ${earlier} \\
        --out coordinates.tsv
    """

    stub:
    """
    touch coordinates.tsv
    """
}
