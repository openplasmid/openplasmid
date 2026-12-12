# Scientific data index

Use this index to find the annotated plasmids, reference catalogues and their build inputs.

For installed desktop apps and Python packages, see the inventory of shipped data and its attribution. For a source checkout, the table below also covers optional local collections. [Package data notices](../docs/installation/DATA-NOTICES.md) · [Checkout setup](../docs/installation/README.md#reference-data)

| Collection | Current holdings | Availability and entry point |
| --- | --- | --- |
| [Restriction enzymes](enzymes/README.md) | 260 curated canonical commercial enzymes + 395 searchable aliases from OpenPlasmid Open Catalogue (`2026-12-05.2`, MIT / CC BY 4.0 / primary literature; non-REBASE) | Generated checkout SQLite from `databases/enzymes/references.json`. The [enzyme guide](enzymes/README.md#rebuild-and-verify) covers lookup, alias resolution, corroboration, and offline rebuilds. |
| [DNA features](features/README.md) | Six regional labels and two complete circular plasmid identities | Released [SQLite database](features/features.sqlite3) and [reviewed manifest](features/references.json). The [source inventory](features/README.md#sources-and-distribution) identifies the two optional source deposits. |
| [Plasmid features](plasmid_features/README.md) | 370 curated cloning landmarks compiled from 9 permissive JSON manifests | Released [SQLite library](plasmid_features/plasmid_features.sqlite3) and [manifests](plasmid_features/manifests/) built from INSDC/RefSeq (`Public Domain`), consensus motifs, `pUC19.gb`, CC0 1.0 Dryad `pBH4-*` maps, and MIT SB2CL maps. |
| [Ligase fidelity](ligase_fidelity/README.md) | Four empirical Golden Gate cycling overhang count matrices (`BsaI-HFv2`, `BsmBI-v2`, `BbsI-HF`, `SapI`) | Released [SQLite database](ligase_fidelity/ligase_fidelity.sqlite3) compiled exclusively from Pryor et al. (2020) *PLOS ONE* Supporting Information (`CC BY 4.0`). |
| [Electrophoresis ladders](ladders/README.md) | 12 DNA profiles and one six-protein size reference, release `2026-11-17.1` | Released [SQLite database](ladders/ladders.sqlite3) and [reviewed manifest](ladders/references.json). The [comparison tables](ladders/README.md#dna-marker-comparisons) identify the quantity verified for each product. |
| [Annotated plasmids](plasmids/README.md) | Seven complete circular reference maps spanning bacterial cloning, bacterial expression and mammalian fluorescence | Four distributed GenBank maps and three optional local comparisons. The [manifest](plasmids/references.json) indexes both. |

Each catalogue guide documents its files, query and build procedures, source terms and verification.

## Data for a local source checkout

Set up the Python environment from the checkout root, then use the following data for each workflow. [Installation guide](../docs/installation/README.md)

| Workflow | Data to keep with the checkout | Scope |
| --- | --- | --- |
| Sequence → Digest | Restriction digests read `databases/enzymes/restriction_enzymes.sqlite3`. Rebuild it offline from `databases/enzymes/references.json`. [Rebuild and verify](enzymes/README.md#rebuild-and-verify) | Uses the curated OpenPlasmid Open Restriction Enzyme Catalogue (`2026-12-05.2`; not NEB REBASE). Of its 260 canonical commercial entries (with 395 searchable isoschizomer and discontinued aliases), 252 support matched-site simulation under the default model, `DpnI` (alias `MalI`) supports the explicit Dam assumption, and 7 additional modification-dependent entries retain substrate diagnostics. [Catalogue coverage and corroboration](enzymes/README.md#digest-evidence) |
| Sequence → Detect labels | Sequence reads `databases/features/features.sqlite3`. The adjacent `references.json` lists the sequence fingerprints and their sources. | Sequence reviews exact label matches against the released database, which contains six regional references and two full-circle fingerprints. [Matching scope](features/README.md#query-the-database) |
| Golden Gate overhang fidelity | Golden Gate assembly reads `databases/ligase_fidelity/ligase_fidelity.sqlite3`. | Supplies empirical Pryor et al. (2020) T4 DNA Ligase overhang ligation matrices for `BsaI-HFv2`, `BsmBI-v2`, `BbsI-HF` (4 bp), and `SapI` (3 bp) under `CC BY 4.0`. [Fidelity catalogue](ligase_fidelity/README.md) |
| Digest, PCR and Gel DNA markers | The previews read `databases/ladders/ladders.sqlite3`. The adjacent `references.json` describes the inputs and comparisons for release `2026-11-17.1`. | The catalogue supplies exact DNA and protein component sizes for the illustrative DNA gel and the supported native previews. Source FASTA is required for a rebuild. [Ladder scope](ladders/README.md#supported-size-previews) |
| Annotated GenBank examples | Use the four `databases/plasmids/maps/` files with their manifest, guide and SB2CL notice. | Release `2026-11-19.2` includes two Dryad maps, the SB2CL reporter and a labeled pUC19 map. The pUC19 source deposit M77789.2 ships alongside the examples. [Verification](plasmids/README.md#restore-and-verify) |

## Linear reference examples

The files below are available offline. Open a GenBank file in Sequence to inspect its map. [README gallery](../README.md#workspace-gallery)

| Record | Contents and provenance | File SHA-256 |
| --- | --- | --- |
| [Complete λ reference](references/J02459.1.gb) | Original GenBank J02459.1 file retrieved on 19 November 2026. It contains 48,502 bases and 188 annotations. The ladder manifest records the sequence checksum. [GenBank deposit](https://www.ncbi.nlm.nih.gov/nuccore/J02459.1) · [Ladder references](ladders/references.json) | `c9cde7c47e892d2ef424f34fe7791cf6643693df77cf847cbe53d57bdc3d057e` |
| [λ gallery edition](references/lambda-landmarks.gb) | Derived from the complete file. It retains the original bases and the 69 original source, gene and CDS annotations with their coordinates and qualifiers. | `d86897f65dd156e7d690533f4409711e2cbe08ff450c0224c4f8af42c5a35a9a` |
| [HIV-1 HXB2 coordinate map](references/HXB2-coordinate-map.gb) | Nine gene spans on the 9,719-position proviral reference axis. All bases are `N` placeholders. GenBank gene locations represent outer spans. [Los Alamos coordinate table](https://www.hiv.lanl.gov/components/sequence/HIV/search/help.html) | `574839f0df85f8fb7ca775e757a66a2eb132fbcff7894d821f20e1c8df8ad0e8` |

## Artifact manifests

At intake, preserve the original bytes and filename before parsing. Record the source or versioned accession, acquisition time when known, format, applicable terms, relative path, byte count and SHA-256. Keep distinct experimental origins even when two files have identical bytes. Assemblies and contigs need specific identifiers.

When registering an artifact, assign a stable ID. Record the parser and version, record count, validation evidence and unsupported fields. Compare records, annotations, topology and names with the source. Derivatives should identify the source revision, operation, settings and result hash. The standalone reader captures originals in memory. Project intake registers the exact capture, parser information and ordered revisions through the [Python repository](../docs/importing_sequences.md#save-and-reopen-a-project).

## Reference updates

Record the catalogue version and SQLite hash with each reproducible analysis. Build a candidate at a fresh path, validate it against its named inputs and compare it with the active version before replacement. Preserve source files, notices and evidence together with the version they describe. The enzyme, feature and ladder guides document their respective rebuild and verification commands.

## Sharing and backup

The entire `databases/sequences/` directory is reserved for unpublished work and ignored by Git. Public examples and README images use the distributed maps and bundled fixtures. Keep local data, checksums and the enzyme rebuild inputs in an independent backup. Verify restored files against their recorded hashes. For a portable sequence project, use `ProjectRepository.backup` to snapshot the project database and every referenced managed file into an independent directory. Reopen the restored copy to verify its closure and hashes.

The [plasmid guide](plasmids/README.md#sources-and-distribution) identifies the four distributed maps, their sources and terms, and the three optional NCBI comparisons.

For standalone catalogue distributions, include the open enzyme references (`databases/enzymes/references.json`, `TESELAGEN-LICENSE.txt`, and `enzymes/README.md`) alongside the feature and ladder databases with their reviewed manifests and catalogue guides, which carry the source-specific terms and attribution. Application packages carry the SQLite/reference catalogue files with their in-database attributions alongside the six bundled OpenPlasmid legal/notice files (`LICENSE`, `TERMS.md`, `PRIVACY.md`, `DATA-NOTICES.md`, `TESELAGEN-LICENSE.txt`, and `SB2CL-LICENSE.txt`). Check release packages for private research data before sharing.
