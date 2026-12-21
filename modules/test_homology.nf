// 4. Decide which snoRNAs at each conserved site are related, with similarity cutoffs that depend on
//    how closely related their species are. One task for all sites, because the cutoffs need them all.
process TEST_HOMOLOGY {
    input:
    path groups, stageAs: 'groups/*'
    path site_columns
    path snornas
    path tree

    output:
    path "pairs.tsv",         emit: pairs
    path "clusters.tsv",      emit: clusters
    path "cluster_pairs.tsv", emit: cluster_pairs
    path "calibration.tsv",   emit: calibration

    script:
    """
    test_homology.py \\
        --groups groups/*.tsv \\
        --site-columns ${site_columns} \\
        --snornas ${snornas} \\
        --tree ${tree} \\
        --z-min ${params.z_min} \\
        --z-default ${params.z_default} \\
        --max-false ${params.max_false} \\
        --min-pairs ${params.min_pairs} \\
        --min-detect ${params.min_detect} \\
        --site-shift ${params.site_shift} \\
        --min-link ${params.min_link} \\
        --cpus ${task.cpus}
    """

    stub:
    """
    touch pairs.tsv clusters.tsv cluster_pairs.tsv calibration.tsv
    """
}
