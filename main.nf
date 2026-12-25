#!/usr/bin/env nextflow
// site2seed-cdsno: from conserved rRNA Nm sites to candidate Rfam SEED alignments for box C/D snoRNA families.

include { VALIDATE_INPUTS; SPECIES_TREE; CHECK_COORDINATES } from './modules/validate_inputs'
include { ALIGN_RRNA; MAP_SITES         } from './modules/map_sites'
include { GROUP_CANDIDATES              } from './modules/group_candidates'
include { TEST_HOMOLOGY                 } from './modules/test_homology'
include { MERGE_GROUPS                  } from './modules/merge_groups'
include { PROPOSE_SEEDS                 } from './modules/propose_seeds'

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

workflow {
    if (!(params.stop_after in [null, 'align', 'map', 'group', 'homology', 'merge'])) {
        error("--stop_after must be 'align', 'map', 'group', 'homology' or 'merge', not '${params.stop_after}'")
    }

    // One entry per species: [ meta, sites table, snoRNA table ]
    species_ch = channel.fromPath(params.species_sheet, checkIfExists: true)
        .splitCsv(header: true, sep: '\t')
        .map { row -> [[id: row.species], dataFile(sheetFile(params.species_sheet, row.sites)), dataFile(sheetFile(params.species_sheet, row.snornas))] }

    // One entry per rRNA molecule: [ rrna, sequences, Rfam CM ]
    rrna_ch = channel.fromPath(params.rrna_sheet, checkIfExists: true)
        .splitCsv(header: true, sep: '\t')
        .map { row -> [row.rrna, dataFile(sheetFile(params.rrna_sheet, row.fasta)), dataFile(sheetFile(params.rrna_sheet, row.cm))] }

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

    snornas_ch = VALIDATE_INPUTS.out.snornas.collect(sort: { tsv -> tsv.name })

    // Optional: compare the snoRNA sequences with their genome coordinates
    if (params.check_coordinates) {
        def previous = file("${params.outdir}/check_coordinates/coordinates.tsv")
        CHECK_COORDINATES(snornas_ch, previous.exists() ? previous : [], SPECIES_TREE.out.tree)
    }

    // 2a. Align rRNAs to their Rfam CMs, once every species has passed step 1
    validated = VALIDATE_INPUTS.out.summary.collect().combine(SPECIES_TREE.out.tree).map { _files -> true }
    ALIGN_RRNA(rrna_ch.combine(validated).map { rrna, fasta, cm, _ok -> [rrna, fasta, cm] })

    // 2b. Map sites to rRNA alignment columns
    if (params.stop_after != 'align') {
        MAP_SITES(
            VALIDATE_INPUTS.out.sites.collect(sort: { tsv -> tsv.name }),
            ALIGN_RRNA.out.alignment.collect(sort: { afa -> afa.name }),
            ALIGN_RRNA.out.pieces.collect(sort: { tsv -> tsv.name }),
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
    // 3. Group candidates by conserved site (one file per alignment column)
    GROUP_CANDIDATES(site_columns, clades)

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
