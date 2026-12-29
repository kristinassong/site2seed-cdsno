#!/usr/bin/env nextflow
// site2seed-cdsno: from conserved rRNA Nm sites to candidate Rfam SEED alignments for box C/D snoRNA families.

include { VALIDATE_INPUTS; SPECIES_TREE; CHECK_COORDINATES } from './modules/validate_inputs'
include { DOWNLOAD_RFAM; LABEL_RFAM     } from './modules/rfam'
include { ALIGN_RRNA; MAP_SITES; ALIGNMENT_PAGE } from './modules/map_sites'
include { GROUP_CANDIDATES              } from './modules/group_candidates'
include { TEST_HOMOLOGY                 } from './modules/test_homology'
include { MERGE_GROUPS                  } from './modules/merge_groups'
include { PROPOSE_SEEDS                 } from './modules/propose_seeds'

// Rfam covariance model of each rRNA (eukaryotic)
def rrnaModels() {
    return ['SSU': 'RF01960', 'LSU': 'RF02543', '5.8S': 'RF00002']
}

// The Rfam release to use. 'latest' is looked up on the Rfam FTP site at every run; without internet, the
// newest release already in rfam_dir is used
def rfamRelease() {
    if (params.rfam_release.toString() != 'latest') {
        return params.rfam_release.toString()
    }
    if (workflow.stubRun) {
        return 'stub'
    }
    def problem = 'no release number in its README'
    try {
        def readme = new java.net.URL(params.rfam_readme).getText(connectTimeout: 20000, readTimeout: 20000)
        def found = readme =~ /(?m)^Release (\d+\.\d+)\s*$/
        if (found.find()) {
            return found.group(1)
        }
    }
    catch (java.io.IOException e) {
        problem = e.toString()
    }
    def folder = file(params.rfam_dir)
    def kept = folder.exists() ? folder.list().findAll { name -> name ==~ /\d+\.\d+/ } : []
    if (!kept) {
        error("Could not look up the latest Rfam release (${problem}), and none is kept in ${params.rfam_dir}")
    }
    def newest = kept.max { name -> name.tokenize('.')[0].toInteger() * 1000 + name.tokenize('.')[1].toInteger() }
    log.warn("Could not look up the latest Rfam release (${problem}): using Rfam ${newest} from ${params.rfam_dir}")
    return newest
}

// Paths in a sheet are relative to the folder of the sheet
def sheetFile(sheet, path) {
    return file(sheet, checkIfExists: true).parent.resolve(path)
}

def dataFile(path) {
    def f = file(path)
    if (!f.exists()) {
        error("File not found: ${path}")
    }
    return f
}

// Without this file the step still runs; an empty list stands for no file
def optionalFile(path) {
    if (path && !file(path).exists()) {
        log.warn("${path} not found: the sources on the alignment page will have no links")
    }
    return path && file(path).exists() ? file(path) : []
}

workflow {
    if (!(params.stop_after in [null, 'align', 'map', 'group', 'homology', 'merge'])) {
        error("--stop_after must be 'align', 'map', 'group', 'homology' or 'merge', not '${params.stop_after}'")
    }

    // One entry per species: [ meta, sites table, snoRNA table ]
    species_ch = channel.fromPath(params.species_sheet, checkIfExists: true)
        .splitCsv(header: true, sep: '\t')
        .map { row -> [[id: row.species], dataFile(sheetFile(params.species_sheet, row.sites)), dataFile(sheetFile(params.species_sheet, row.snornas))] }

    // One entry per rRNA molecule: [ rrna, sequences ]
    rrna_ch = channel.fromPath(params.rrna_sheet, checkIfExists: true)
        .splitCsv(header: true, sep: '\t')
        .map { row ->
            if (!rrnaModels().containsKey(row.rrna)) {
                error("${params.rrna_sheet}: rrna must be ${rrnaModels().keySet().join(', ')}, not '${row.rrna}'")
            }
            [row.rrna, dataFile(sheetFile(params.rrna_sheet, row.fasta))]
        }

    // 1. Validate inputs and build the species tree
    rrna_fastas = rrna_ch.toList().map { rows -> [rows.collect { row -> row[0] }, rows.collect { row -> row[1] }] }
    VALIDATE_INPUTS(species_ch, rrna_fastas)
    SPECIES_TREE(file(params.species_sheet, checkIfExists: true))

    // One table with the validation counts of every species
    VALIDATE_INPUTS.out.summary.collectFile(
        name: 'validation_summary.tsv',
        keepHeader: true,
        sort: { tsv -> tsv.name },
        storeDir: "${params.outdir}/validate_inputs",
    )

    // One list of everything flagged, for review
    VALIDATE_INPUTS.out.flags.collectFile(
        name: 'validation_flags.tsv',
        keepHeader: true,
        sort: { tsv -> tsv.name },
        storeDir: "${params.outdir}/validate_inputs",
    )

    // Optional: compare the snoRNA sequences with their genome coordinates
    if (params.check_coordinates) {
        def previous = file("${params.outdir}/check_coordinates/coordinates.tsv")
        CHECK_COORDINATES(VALIDATE_INPUTS.out.snornas.map { _meta, tsv -> tsv }.collect(sort: { tsv -> tsv.name }), previous.exists() ? previous : [], SPECIES_TREE.out.tree)
    }

    // 2a. Download Rfam (once per release) and take out the CMs of the rRNAs, and write down the release used
    def release = rfamRelease()
    log.info("Rfam release: ${release}")
    channel.of("${release}\n").collectFile(name: 'rfam_release.txt', storeDir: "${params.outdir}/align_rrna")
    DOWNLOAD_RFAM(release, rrnaModels().values().toList())
    cm_ch = DOWNLOAD_RFAM.out.rrna_cms.flatten().map { cm -> [cm.baseName, cm] }

    // 2b. Label the snoRNAs with their current Rfam family and clan
    LABEL_RFAM(VALIDATE_INPUTS.out.snornas, DOWNLOAD_RFAM.out.rfam)
    snornas_ch = LABEL_RFAM.out.snornas.collect(sort: { tsv -> tsv.name })

    // 2c. Align rRNAs to their CMs, once every species has passed step 1
    validated = VALIDATE_INPUTS.out.summary.collect().combine(SPECIES_TREE.out.tree).map { _files -> true }
    ALIGN_RRNA(
        rrna_ch.map { rrna, fasta -> [rrnaModels()[rrna], rrna, fasta] }
            .join(cm_ch)
            .combine(validated)
            .map { _accession, rrna, fasta, cm, _ok -> [rrna, fasta, cm] }
    )

    // One table with the rRNAs that are stored as pieces
    ALIGN_RRNA.out.pieces.collectFile(
        name: 'rrna_pieces.tsv',
        keepHeader: true,
        sort: { tsv -> tsv.name },
        storeDir: "${params.outdir}/align_rrna",
    )

    // 2d. Map sites to rRNA alignment columns
    if (params.stop_after != 'align') {
        MAP_SITES(
            VALIDATE_INPUTS.out.sites.collect(sort: { tsv -> tsv.name }),
            ALIGN_RRNA.out.alignment.collect(sort: { afa -> afa.name }),
            ALIGN_RRNA.out.pieces.collect(sort: { tsv -> tsv.name }),
        )

        // 2e. Web page of the alignments with the Nm sites, guide snoRNAs and Rfam labels
        ALIGNMENT_PAGE(
            MAP_SITES.out.site_columns,
            ALIGN_RRNA.out.alignment.collect(sort: { afa -> afa.name }),
            ALIGN_RRNA.out.pieces.collect(sort: { tsv -> tsv.name }),
            snornas_ch,
            SPECIES_TREE.out.clades,
            SPECIES_TREE.out.tree,
            file("${projectDir}/assets/nm_alignment.html", checkIfExists: true),
            optionalFile(params.references),
            release,
        )

        if (params.stop_after != 'map') {
            COLUMNS_TO_SEEDS(MAP_SITES.out.site_columns, snornas_ch, SPECIES_TREE.out.tree, SPECIES_TREE.out.clades)
        }
    }
}

// Steps 3 to 6
workflow COLUMNS_TO_SEEDS {
    take:
    site_columns
    snornas_ch
    tree
    clades

    main:
    // 3. Group the snoRNAs to compare (one file per alignment column, or per pair of
    //    neighbouring columns)
    GROUP_CANDIDATES(site_columns, snornas_ch, clades)

    if (params.stop_after != 'group') {
        // 4. Test homology within each site, taking the species tree into account
        TEST_HOMOLOGY(GROUP_CANDIDATES.out.groups, site_columns, snornas_ch, tree)
    }

    if (!(params.stop_after in ['group', 'homology'])) {
        // 5. Merge groups across sites, so each snoRNA ends up in one family
        MERGE_GROUPS(TEST_HOMOLOGY.out.clusters, TEST_HOMOLOGY.out.pairs, tree)
    }

    if (!(params.stop_after in ['group', 'homology', 'merge'])) {
        // 6. Propose new and revised SEED alignments
        PROPOSE_SEEDS(
            MERGE_GROUPS.out.families,
            TEST_HOMOLOGY.out.pairs,
            site_columns,
            snornas_ch,
            params.rfam_seed ? file(params.rfam_seed, checkIfExists: true) : [],
        )
    }
}
