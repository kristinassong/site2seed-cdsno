# site2seed-cdsno

Function-guided clustering of box C/D snoRNAs at conserved rRNA 2'-O-methylation sites to propose Rfam SEED alignments for new and revised families.

Box C/D snoRNAs guide 2'-O-methylation (Nm) of rRNA. Many of these sites are conserved between distant species, even where the snoRNA sequences have changed too much to be matched by sequence alone. This pipeline starts from the sites: it places the Nm sites of all species in one rRNA alignment and groups the snoRNAs that guide the same site, or a site next to it.

| Step | What it does | Status |
|---|---|---|
| 1 | Validate the input tables and build the species tree | done |
| 2 | Align the rRNAs, map the Nm sites, and label the snoRNAs with their current Rfam family | done |
| 3 | Group the snoRNAs that guide the same or a neighbouring site | done |
| 4 | Build candidate families from the groups | in development |
| 5 | Propose SEED alignments | in development |

This README describes steps 1 to 3. Steps 4 and 5 will be added when they are finished.

## Requirements

- [Nextflow](https://www.nextflow.io/) 24.10 or later
- The tools in [environment.yml](environment.yml): Python 3.12, NumPy, MAFFT and Infernal
- Internet access, for NCBI Taxonomy (step 1) and Rfam (step 2)

Install the tools with conda:

```bash
conda env create -f environment.yml
conda activate site2seed-cdsno
```

or build the Docker image and add `-profile docker` to the commands below:

```bash
docker build -t site2seed-cdsno:0.1.0 .
```

## Quick start

Run steps 1 to 3 on the small test set (a few neighbouring LSU sites in human, yeast and *Arabidopsis*):

```bash
nextflow run main.nf -profile test --stop_after group --outdir results_test
```

Run steps 1 to 3 on your own data:

```bash
nextflow run main.nf --stop_after group -resume
```

`-resume` reuses the steps that have not changed since the last run. The first run, including the test run, also downloads Rfam, which is kept in `data/rfam/` (about 700 MB on disk).

## Input

The input data are not part of this repository. Put them in `data/`, or give other paths with `--species_sheet` and `--rrna_sheet`. All tables are tab-separated, and empty or `NA` means unknown. The files in [tests/inputs](tests/inputs) are a working example.

| File | Content |
|---|---|
| `data/species.tsv` | One row per species: `species`, `sites` (path of its Nm site table), `snornas` (path of its snoRNA table). Optional: `clade`, to replace the clade taken from NCBI |
| `data/rrna.tsv` | One row per rRNA: `rrna` (`SSU`, `LSU` or `5.8S`), `fasta` (path) |
| `data/references.tsv` | Optional. Links for the sources on the alignment page: `reference`, `journal`, `doi`, `url` |

Paths are relative to the folder of the sheet. Species are written as `Homo_sapiens`, and rRNA records are named `<species>_<rRNA>_rRNA`, for example `Homo_sapiens_28S_rRNA`.

### snoRNA table: one row per snoRNA

| Column | Required | Content |
|---|---|---|
| `species` | yes | As in `species.tsv` |
| `snorna_id` | yes | Unique within the species |
| `sequence` | yes | RNA or DNA |
| `accession`, `start`, `end`, `strand` | yes | Genome location, 1-based, with `start` ≤ `end` and strand `+` or `-` |
| `name` | | Gene name, for example SNORD24 |
| `box_c`, `box_d_prime`, `box_c_prime`, `box_d` | | Start of each box in the sequence, 1-based. Several D′ boxes are separated by commas |
| `guide_d_prime`, `guide_d` | | Guide sequence, ending right before box D′ or D |
| `reference` | | Source |

### Nm site table: one row per snoRNA and site

| Column | Required | Content |
|---|---|---|
| `species`, `snorna_id` | yes | As in the snoRNA table |
| `rrna` | yes | rRNA as named in the FASTA file, for example `18S`, `28S` or `5.8S` |
| `position` | yes | Position in that rRNA, 1-based |
| `nucleotide` | yes | Must match the rRNA |
| `modification` | yes | `Nm`; other rows are skipped |
| `guide`, `guide_box` | | Guide sequence for this site, and its box (`D` or `D'`) |
| `reference` | | Source |

## Steps

### 1. Validate the inputs

**Tables.** Every snoRNA and every site is checked: the rRNA nucleotide, box motifs, coordinates, sequence length, duplicates, and how the guide pairs with the site.

- Nothing is dropped. Problems are flagged, and only rows with a data problem, such as a wrong nucleotide, are skipped later (`usable` = `no`).
- Given values are never replaced. Boxes C and D are searched for only if no position is given, and guides only if none is given for the site.
- The pairing is described, not judged. Every snoRNA–site link in the input is used, whatever its pairing. The expected pairing is at the 5th nucleotide upstream of box D or D′ (the +5 rule); some guides use the 6th.
- The run stops only if a file cannot be read, or if a required column or an rRNA sequence is missing.

**Species tree.** The tree and the clades come from NCBI Taxonomy. The tree shows relationships only; its branch lengths have no meaning.

**Coordinates (optional).** With `--check_coordinates`, every snoRNA sequence is compared with the sequence at its genome location in NCBI. This takes at least 6 minutes per 1,000 snoRNAs.

### 2. Align the rRNAs and map the sites

- **Rfam** is downloaded once per release. The latest release is used unless `--rfam_release` is given.
- **Labels.** Each snoRNA gets the Rfam family and clan it matches now (`cmscan`, with the threshold of each family). These labels are for information only and never affect the grouping.
- **Alignment.** The rRNAs are aligned to the Rfam models of SSU (RF01960), LSU (RF02543) and 5.8S (RF00002) with `cmalign`. rRNAs stored in pieces, as in *Trypanosoma* and *Euglena*, are joined first.
- **Sites.** Each Nm site gets the ID of its alignment column, for example `SSU_639`. Sites with the same ID are at the same place in the rRNA. These IDs can change when species are added or removed; `model_position` does not.
- **Page.** `Nm_alignment.html` shows the alignments with every site, its guide snoRNAs and their Rfam families. It opens in any browser.

### 3. Group the snoRNAs

Sharing a site makes snoRNAs candidates for the same family. It does not prove that they are related; that is looked at in step 4.

A SEED needs at least 2 different sequences. They can come from one species, but such a group is weaker evidence: the sequences may be recent copies of one gene, which say little about what is conserved. Sites guided in one species are therefore kept, and marked `one_species`.

Every site is one of these cases:

| Case | Meaning | Group made |
|---|---|---|
| `conserved` | Guided in 2 or more species | yes |
| `insert` | Same, but in a part of the rRNA that does not fit the Rfam model, where the alignment is less reliable | yes |
| `one_species` | Guided by several snoRNAs of one species | yes |
| `one_snorna` | Guided by a single snoRNA | no |

**Neighbouring sites.** A guide can shift by one or two nucleotides during evolution and then modify a different position. Two sites at most 2 nt apart therefore also get a group together, named like `SSU_1993-1995`, if they have two or more snoRNAs between them.

- The nucleotides do not have to be the same, because a shifted guide modifies whatever nucleotide is there.
- One species is enough, because a gene can be copied within a species and the guide of the copy can then shift.
- The two sites are not merged. Each site keeps its own group, and the extra group only means that these snoRNAs are compared too.

For example, yeast snR39b guides `LSU_2197` and yeast snR39 guides `LSU_2199`, both from box D. The group `LSU_2197-2199` makes sure that the snoRNAs of these two sites are compared.

snoRNAs without a candidate in another species are listed separately. They may have homologs in species that are not in the input.

### 4. Build candidate families

*In development.* This step will use the snoRNA sequences to sort the groups of step 3 into candidate families.

### 5. Propose SEED alignments

*In development.* This step will turn the reviewed families into SEED alignments for Rfam.

## Output

Everything is written to `results/`, or to the folder given with `--outdir`.

| Step | File | Content |
|---|---|---|
| 1 | `validate_inputs/<species>_modifications.validated.tsv` | All sites, with the result of every check |
| 1 | `validate_inputs/validation_flags.tsv` | Everything that was flagged, one line each |
| 1 | `validate_inputs/validation_summary.tsv` | Counts per species |
| 1 | `species_tree/` | The tree (`.nwk`, `.svg`) and the clade of every species |
| 1 | `check_coordinates/coordinates.tsv` | Only with `--check_coordinates` |
| 2 | `label_rfam/<species>_snoRNA.rfam.tsv` | All snoRNAs, with the checks of step 1 and their Rfam family and clan |
| 2 | `align_rrna/<rRNA>_cmalign.fa` | rRNA alignments |
| 2 | `align_rrna/rrna_pieces.tsv` | Where each piece of a joined rRNA starts |
| 2 | `align_rrna/rfam_release.txt` | The Rfam release used |
| 2 | `map_sites/site_columns.tsv` | All usable sites, with their site ID |
| 2 | `alignment_page/Nm_alignment.html` | The rRNA alignments with the sites and guide snoRNAs |
| 3 | `group_candidates/groups/*.tsv` | The snoRNAs of each group |
| 3 | `group_candidates/site_summary.tsv` | Every site, with its case and its numbers of species and snoRNAs |
| 3 | `group_candidates/neighbouring_sites.tsv` | Pairs of neighbouring sites |
| 3 | `group_candidates/snornas_without_partner.tsv` | snoRNAs without a candidate in another species |

Columns and labels are explained at the top of the scripts in [bin](bin), for example [validate_inputs.py](bin/validate_inputs.py) and [group_candidates.py](bin/group_candidates.py). Nextflow's run report is in `pipeline_info/`.

## Options

| Option | Default | Meaning |
|---|---|---|
| `--species_sheet` | `data/species.tsv` | Species sheet |
| `--rrna_sheet` | `data/rrna.tsv` | rRNA sheet |
| `--references` | `data/references.tsv` | Links of the sources; optional |
| `--outdir` | `results` | Results folder |
| `--stop_after` | none | `align` (rRNA alignment), `map` (end of step 2) or `group` (end of step 3) |
| `--check_coordinates` | `false` | Compare the snoRNAs with their genome coordinates |
| `--rfam_release` | `latest` | Rfam release, for example `15.2` to repeat an earlier run |
| `--rfam_dir` | `data/rfam` | Where Rfam is kept |
| `--reference` | `Homo_sapiens` | Species whose rRNA numbering is given next to each site |
| `--min_species` | `2` | Species needed for a site to count as conserved |
| `--max_site_distance` | `2` | Largest distance in nt between neighbouring sites |

To repeat a run exactly, use the same Rfam release and the same input. The species tree uses the current NCBI Taxonomy, which can change.
