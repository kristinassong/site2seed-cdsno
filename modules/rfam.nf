// 2a. Download all models of one Rfam release (needs internet) and take out the models of the rRNAs.
//     Everything is kept in <rfam_dir>/<release>, so each release is downloaded only once. The full
//     Rfam.cm, ready for cmscan, and Rfam.clanin are for labelling snoRNAs with their current family.
process DOWNLOAD_RFAM {
    tag "Rfam ${release}"
    storeDir "${workflow.stubRun ? "${workflow.workDir}/stub_rfam" : "${params.rfam_dir}/${release}"}"   // a stub run must not leave empty models there

    input:
    val release
    val accessions

    output:
    path(accessions.collect { accession -> "${accession}.cm" }), emit: rrna_cms
    tuple path("Rfam.cm"), path("Rfam.cm.i1{f,i,m,p}"), path("Rfam.clanin"), emit: rfam

    script:
    """
    download_rfam.py --release ${release}
    for accession in ${accessions.join(' ')}; do
        cmfetch -o \$accession.cm Rfam.cm \$accession
    done
    cmpress Rfam.cm
    """

    stub:
    """
    touch ${accessions.collect { accession -> "${accession}.cm" }.join(' ')} Rfam.cm Rfam.cm.i1f Rfam.cm.i1i Rfam.cm.i1m Rfam.cm.i1p Rfam.clanin
    """
}

// 2b. Label one species' snoRNAs with their current Rfam family and clan (cmscan). Only a label: the
//     grouping in steps 3 to 5 does not read it. Hits below a family's own threshold (GA) do not count.
process LABEL_RFAM {
    tag "${meta.id}"

    input:
    tuple val(meta), path(snornas)
    tuple path(cm), path(pressed), path(clans)

    output:
    path "${meta.id}_snoRNA.rfam.tsv", emit: snornas

    script:
    """
    label_rfam.py fasta --snornas ${snornas} --out sequences.fa
    touch hits.tblout
    if [ -s sequences.fa ]; then
        cmscan --cpu ${task.cpus} --cut_ga --rfam --nohmmonly --toponly --fmt 2 --clanin ${clans} \\
            --tblout hits.tblout -o /dev/null ${cm} sequences.fa
    fi
    label_rfam.py table --snornas ${snornas} --hits hits.tblout --out ${meta.id}_snoRNA.rfam.tsv
    """

    stub:
    """
    touch ${meta.id}_snoRNA.rfam.tsv
    """
}
