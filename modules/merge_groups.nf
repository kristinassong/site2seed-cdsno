// 5. Combine the per-site clusters, so a snoRNA guiding two sites gets one family.
//    Patchy clusters are kept but marked for review; disputed snoRNAs go to conflicts.tsv.
process MERGE_GROUPS {
    input:
    path clusters
    path pairs
    path tree

    output:
    path "families.tsv",       emit: families
    path "family_members.tsv", emit: members
    path "conflicts.tsv",      emit: conflicts

    script:
    """
    merge_groups.py \\
        --clusters ${clusters} \\
        --pairs ${pairs} \\
        --tree ${tree} \\
        --min-link ${params.min_link} \\
        --out families.tsv \\
        --members family_members.tsv \\
        --conflicts conflicts.tsv
    """

    stub:
    """
    touch families.tsv family_members.tsv conflicts.tsv
    """
}
