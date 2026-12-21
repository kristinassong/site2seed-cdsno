// 3. Find conserved sites and write one file per site, listing every snoRNA that guides it.
//    Sharing a site only makes snoRNAs candidates; it is not evidence of homology.
process GROUP_CANDIDATES {
    input:
    path site_columns
    path clades

    output:
    path "groups/*.tsv",        emit: groups
    path "conserved_sites.tsv", emit: summary

    script:
    """
    group_candidates.py \\
        --site-columns ${site_columns} \\
        --clades ${clades} \\
        --min-species ${params.min_species} \\
        --outdir groups \\
        --summary conserved_sites.tsv
    """

    stub:
    """
    mkdir groups
    touch groups/LSU_3169.tsv groups/SSU_2546.tsv conserved_sites.tsv
    """
}
