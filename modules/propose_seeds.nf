// 6. Compare each family with current Rfam, label it (new, expand, covered, merge, split, unresolved),
//    and write a box-anchored Stockholm alignment. Families to review get a warning in theirs.
process PROPOSE_SEEDS {
    input:
    path families
    path pairs
    path site_columns
    path snornas
    path rfam_seed // [] when --rfam_seed is not set

    output:
    path "seeds/*.sto",        emit: seeds, optional: true
    path "decisions.tsv",      emit: decisions
    path "needs_homologs.tsv", emit: needs_homologs
    path "sequences.tsv",      emit: sequences

    script:
    def seed_arg = rfam_seed ? "--rfam-seed ${rfam_seed}" : ''
    """
    propose_seeds.py \\
        --families ${families} \\
        --pairs ${pairs} \\
        --site-columns ${site_columns} \\
        --snornas ${snornas} \\
        --min-seqs ${params.min_seed_seqs} \\
        ${seed_arg} \\
        --cpus ${task.cpus} \\
        --outdir seeds \\
        --decisions decisions.tsv \\
        --needs-homologs needs_homologs.tsv \\
        --sequences sequences.tsv
    """

    stub:
    """
    mkdir seeds
    touch seeds/family_0001.sto decisions.tsv needs_homologs.tsv sequences.tsv
    """
}
