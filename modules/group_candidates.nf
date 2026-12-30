// 3. Find the snoRNAs to compare, one file per site: sites guided in several species, and sites with
//    several snoRNAs in one species. Two neighbouring sites (at most max_site_distance nt apart) also get a
//    file. Sharing a site only makes snoRNAs candidates; it is not evidence of homology. snoRNAs without a
//    candidate in another species are listed apart.
process GROUP_CANDIDATES {
    input:
    path site_columns
    path snornas
    path clades

    output:
    path "groups/*.tsv",        emit: groups
    path "site_summary.tsv", emit: summary
    path "neighbouring_sites.tsv", emit: neighbours
    path "snornas_without_partner.tsv", emit: no_partner

    script:
    """
    group_candidates.py \\
        --site-columns ${site_columns} \\
        --snornas ${snornas} \\
        --clades ${clades} \\
        --min-species ${params.min_species} \\
        --max-distance ${params.max_site_distance} \\
        --outdir groups \\
        --summary site_summary.tsv \\
        --neighbours neighbouring_sites.tsv \\
        --no-partner snornas_without_partner.tsv
    """

    stub:
    """
    mkdir groups
    touch groups/LSU_3169.tsv groups/SSU_2546.tsv site_summary.tsv neighbouring_sites.tsv snornas_without_partner.tsv
    """
}
