# Import and export sequences

The shared importer reads GenBank, FASTA, explicitly typed text, binary SnapGene DNA and ABIF chromatogram files into isolated `SequenceRevision` objects. The shared writer exports a single revision to GenBank, binary SnapGene DNA, FASTA or plain text. Python callers and the desktop workspace use the same adapter. The desktop opens files in independent record tabs and confirms a new multi-record batch before adding it. Native projects retain captured originals and exact named revisions. [Python project API](#save-and-reopen-a-project)

Use **File → Open sequence…** to select several files, or drag them together onto the workspace. You can mix supported sequence formats. Each record opens in its own tab, and reopening a sequence reuses its existing tab. Files that need review are presented in order. Cancel stops the remaining imports and keeps the tabs already opened. If a file cannot be read, the workspace continues with the others and shows the failed filenames.

The desktop launcher also accepts multiple paths, for example `openplasmid plasmid.gb reads.fasta`.

## Chromatograms and read quality

Open an `.ab1` or `.abi` file to inspect the calls, four channel signals and available Phred scores. The viewer displays the signals supplied in the file. Consult the provider’s provenance to distinguish instrument fluorescence from a software-generated trace. For a reference and one or more reads, select the files together in **Open sequence…** or drop them together. For example, `Sample.gbk`, `Sample_consensus.fasta` and `Sample_forward.ab1` open as one annotated record when both reference files contain the same bases. The importer prefers GenBank, then SnapGene, then nucleotide FASTA. Matching uses the sample name and folder. Equal-priority references and differing sequences remain separate. Opening just one file can show a companion button. Click it to attach the read or open its reference.

For reads with unrelated filenames, open the intended DNA record and use **File → Attach chromatograms…**. When placing a read on another record, OpenPlasmid uses modified Mott trimming with an error-probability cutoff of 0.05 when qualities are available. Opening an ABIF on its own displays every original call, including low-quality ends. The **Sequencing** tab also displays an ambiguously placed read in its own coordinates. On a mapped reverse read, the display reverses the scans and swaps complementary dye channels. A read insertion has no corresponding reference base.

The **Chromatogram** and **Quality scores** layers control the sequence detail display and its figure exports. Hover over a mapped peak in Sequence or Alignment to inspect the base, Phred score, positive signal share of each channel and visible read coverage. In **Sequencing**, select **Low-quality calls (Q < 20)** and use the arrows to review them. Saving a named revision in a native project retains its attached captures and their placements.

The reader uses analyzed channels when present and reports when it falls back to raw channels or lacks quality values. SnapGene intake checks for embedded ABIF data. If the map reports an unsupported alignment encoding, attach the original trace. An exported chromatogram preserves the original read orientation, calls, included quality scores, peak locations and channels. This also applies when you export a read shown on the reverse strand. The original capture retains additional instrument tags and alternate calls. [Applied Biosystems ABIF specification](https://archive.gfjc.fiu.edu/workshops/resources/literature/Genetic_Analysis_and_Interpretation/06_ABIF_File_Format.pdf) · [Biopython ABI reader](https://biopython.org/docs/latest/api/Bio.SeqIO.AbiIO.html)

Use **Sequencing** to inspect uncompressed or gzip-compressed, four-line Phred+33 FASTQ files. You can open several files together, including alongside reference and trace files. Each FASTQ gets its own report with read and base counts, shortest and longest reads, mean read length, mean per-base Phred, and the fractions of base calls at or above Q20 and Q30. Select a report to export it as JSON or Markdown, or run the offline command directly.

```sh
python -m openplasmid.operations.read_quality reads.fastq.gz --output reads_qc.json
```

## Environment and setup

To choose an exchange format, start with [supported inputs and fidelity](#supported-inputs-and-fidelity). To keep captured originals and named revisions together, use [save and reopen a project](#save-and-reopen-a-project).

Install Python dependencies from the checkout root using the
[installation guide](installation/README.md) (which covers the project-local environment
and the Conda alternative) to run the headless Python scientific engine; compiled desktop
installers provide the GUI launcher (`openplasmid`). New digests also need the local enzyme catalogue.
[Data requirements](../databases/README.md#data-for-a-local-source-checkout)

## Run the example

For automatic dispatch between supported formats:

```python
from pathlib import Path

from openplasmid.io.formats import readSequence

result = readSequence(Path("databases/plasmids/maps/pUC19.gb"))
sequence = result.records[0]

print(result.formatName, sequence.name, len(sequence), sequence.topology)
print(len(sequence.features), result.warnings)
```

The default `moleculeType=None` interprets FASTA automatically for each record. In generic `.fasta`, `.fa` and `.fas` files, DNA-compatible letters default to DNA, U without T indicates RNA, and other supported amino-acid letters indicate protein. Nucleotide-compatible letters are also compatible with some proteins. `result.warnings` and **File → Import details…** flag that inference as ambiguous. A nucleotide-only record containing both T and U is rejected when automatic interpretation is ambiguous.

`.faa` supplies a protein hint and `.frn` an RNA hint; the selected alphabet is validated, with no fallback to another type. No type is guessed from header descriptions. For a known ambiguous FASTA, Python callers can explicitly set `moleculeType="DNA"`, `"RNA"` or `"protein"`; this override applies to every record and takes precedence over a filename hint. The optional CLI `--molecule-type` offers the same override. Ordinary desktop FASTA intake also interprets each record automatically. Headerless plain text prompts for its molecule type unless the launcher already received `--molecule-type`. **File → Paste sequence…** opens a separate capture for explicitly typed clipboard text. Any formatting changes are shown before intake.

SnapGene intake uses the file's declared DNA metadata and ignores a FASTA override. A SnapGene cookie selects binary intake. A GenBank LOCUS selects GenBank, including under a mismatched extension. Other `.dna` candidates undergo binary validation. A FASTA header under `.txt` selects FASTA. Explicit protein text intake accepts literal amino-acid groups such as `LOCUS ACDEFG`. A leading UTF-8 byte order mark in a plain-text file is preserved in the original capture and excluded from the sequence letters.

## Available interface

Python interfaces below use camelCase. Biopython source keys such as `annotations["molecule_type"]` retain their original spelling.

| Interface | Behavior |
| --- | --- |
| `readSequence(path, *, moleculeType=None, formatName=None, confirmNormalization=None, ...)` | Recognize GenBank, FASTA, binary SnapGene or ABIF and validate the entire batch. For headerless text, pass `formatName="text"` and a molecule type. Use the confirmation callback when removing whitespace. |
| `readGenbank(path)` | Read one or more complete annotated DNA records in source order |
| `readText(path, *, moleculeType, confirmNormalization=...)`, `readPastedText(text, ...)` | Read one explicitly typed literal sequence. Review grouping and line breaks before accepting normalized input |
| `writeSequence(revision, path, *, formatName=None, header=None, confirm=None, protectedPaths=(), omitUnstrandedFeatures=False)` | Stage one export beside its destination, reopen it and present the fidelity report before replacement |
| `readFasta(path, *, moleculeType=None)` | Read FASTA with automatic interpretation, or one explicit type override for every record |
| `readSnapgene(path)`, `writeSnapgeneBytes(revision)` | Read or serialize one binary SnapGene DNA record (`writeSequence` stages and verifies `.dna` exports before replacement) |
| `readAbif(path)`, `writeAbif(trace, path, protectedPaths=...)` | Read an ABIF trace, or export it with native and Biopython round-trip validation before publication. Pass source paths to protect existing captures. |
| `SequenceImportResult` | `records`, `captureBytes`, `sourcePath`, `source` (original filename, byte count and SHA-256), `sourceOrigin`, `interpretation`, `warnings`, `biopythonVersion` and `formatName` |
| `sequence.sequence`, `len(sequence)` | Stored letters (GenBank normalizes case) and order; nucleotide count or protein residue count |
| `sequence.name`, `sourceId`, `description` | Imported identity/header; SnapGene missing/unknown identifiers fall back to the filename stem |
| `recordId`, `revisionId`, `contentDigest` | Fresh intake identities and a versioned fingerprint; equal content may have different generated IDs |
| `moleculeType`, `topology`, `strandState` | Validated interpretation (inferred or explicitly supplied for FASTA), declared topology or `None`, duplex for `ds-DNA` or explicit duplex geometry, otherwise unknown for nucleic acids |
| `moleculeDeclaration`, `references`, `dbxrefs` | Deposited molecule declaration, immutable ordered citations with zero-based half-open ranges, and record-level database cross-references |
| `features`, `getFeature(featureId)` | Immutable feature projections with snapshot-local IDs, ordered parts, strands, labels and display qualifiers |
| `annotations`, `toSeqRecord()` | Independent mutable copies; changes cannot alter the snapshot |
| `SequenceRevision.fromSeqRecord(record, moleculeType=...)` | Capture a fully specified record with supported metadata/features; reject unsupported content explicitly |

`FeaturePart` reports exactness/selectability along with zero-based half-open bounds and the original location text. Only exact, nonempty local parts are selectable. Compound, fuzzy, remote and unknown locations remain represented; a multipart feature is never reduced to its bounding interval. Use `feature.qualifierDisplayItems()` for display strings and `feature.presenceOnlyQualifiers` to identify valueless flags. Use `toSeqRecord()` for the supported original types.

A standalone read allocates fresh IDs. Accepting a known source in a project returns its existing intake IDs. A first named save preserves record and feature identities, including when a new name requires a distinct revision. The content fingerprint covers supported features, publication ranges, cross-references and strand evidence. Reimporting identical content from a new location preserves that digest. Fragment candidates with explicit duplex geometry use a v4 content fingerprint that includes strand spans and ends. Native saves preserve that geometry. Sequence exchange writes the aligned forward reference and reports the omitted physical information before publication.

The private `_record` is implementation state. Use `toSeqRecord()` for external work. This ownership boundary protects ordinary API use; it is not a security sandbox against deliberate private-attribute mutation.

## Supported inputs and fidelity

File intake accepts regular files, including hard links and symbolic links to regular files. A missing link target, directory, named pipe or device produces a read error. For a symbolic link, the capture keeps the selected filename and the resolved source path.

FASTA extensions `.fasta`, `.fa`, `.fas`, `.fna`, `.faa` and `.frn` work case-insensitively. Valid FASTA content under another extension, including `.txt`, is accepted with a warning. Headerless input requires explicit text mode and a molecule type. UTF-8, optional BOM, common newlines, wrapped lines, multiple records and IUPAC ambiguity letters are supported. Protein input accepts standard/ambiguous amino-acid letters, U/O and `*`.

Empty records, NUL bytes in headers, comments, gaps, digits, non-ASCII sequence symbols, whitespace inside sequence lines and malformed content are rejected. One invalid record rejects the whole intake. FASTA carries no structured annotations, topology, duplex ends or history.

SnapGene intake uses Biopython for the DNA record, declared topology, supported annotations and notes. OpenPlasmid also checks the native feature and primer-site packets for range and direction evidence.

- Appearance, feature colors, source history, some notes/attributes and gap segments are not retained by the parser. Unknown packet types are reported when present.
- The feature inspector shows the source direction and current strand. Omitted, nondirectional and bidirectional features have selectable base intervals and appear without an arrow. A strand-dependent copy or translation requires a single strand. Assigning a strand creates a new revision and retains the source declaration. GenBank export lists every unresolved feature. A native project retains these annotations, while FASTA and plain text carry the sequence alone.
- OpenPlasmid checks the inclusive endpoints in native feature packets (1-based) and primer-site packets (0-based) against the sequence length before constructing their intervals. Equal endpoints represent one base in these ranges. Only circular records can wrap the origin. Native between-base point-feature encoding remains unverified. [SnapGene point features](https://support.snapgene.com/hc/en-us/articles/10383903751828-Create-a-Point-Feature)
- Import details report HTML-only qualifier values. Valueless flags such as `pseudo` survive intake and project reopening. The Features and Selection details panels show a valueless flag as `pseudo: present` and preserve a literal value such as `pseudo: None`. The export review reports changes when it unfolds multiline SnapGene comments into a GenBank definition.
- Imported `primer_bind` entries are binding annotations, not a primer library. The reader filters binding sites; full oligo sequences and thermal metadata are not retained.
- Imported translation qualifiers are source values, not recomputed translations. Strand/duplex state and terminal chemistry remain unknown.
- A reverse-strand feature crossing the circular origin can have uncertain part order. Stored copy joins its selected parts in imported order. For that whole feature, **Copy rev-comp** and CDS translation report the uncertainty and return no sequence. You can still select and copy an individual exact segment. OpenPlasmid carries this uncertainty with the annotation into new digest and PCR products and discloses it in the GenBank export review. OpenPlasmid recognizes the warning on reopening. If an older standalone output has already lost that evidence, reopen its original SnapGene source to recover the warning.

The original `.dna` remains authoritative. Review `result.warnings` or **File → Import details…** for the intake report. Non-DNA SnapGene cookie kinds, duplicate cookie/DNA packets, `<!DOCTYPE>`/`<!ENTITY>` DTD declarations inside XML feature or primer-site packets, origin-wrapping segments on a linear record and corrupt or truncated files fail visibly without replacing the previous GUI document. NUL bytes in qualifier keys/values or preferred names are rejected explicitly.

Per-letter annotations are outside the current snapshot boundary. New snapshots reject unsupported metadata types, local coordinate bounds outside the record and incompatible molecule metadata. Complement, reverse complement and validated CDS translation have their own controls and source-location limits. Binary SnapGene `.dna` export writes DNA sequence, topology, annotated features, primer binding sites and synthetic notes, reopening the staged `.dna` record to verify round-trip fidelity before replacement.

Plain text and FASTA carry sequence letters without feature annotations. After opening an unannotated DNA record, the desktop searches for open reading frames. Choose the candidates to add to your draft, then save a named record in a project to retain the annotations.

The Python readers default to 64 MiB per capture and 200 records per batch. The desktop also limits rendered sequence letters.

## Annotated GenBank and sequence-only exports

Open a GenBank file through **Open…**, the launcher or `readSequence`. The shared reader checks record framing, declared length, DNA letters, topology, feature locations, qualifiers and citation structure before returning any revision. A batch fails if a record contains an embedded NUL, a malformed or repeated `VERSION` field, multiple `SOURCE` fields, or multiple `PUBMED` identifiers in one citation. If a later record is malformed, the error identifies its one-based record number and the entire import fails. Each revision has a one-based `sourceOrdinal`. The import result keeps the full capture in memory, including fields outside the parser's model. File intake records the supplied filename and the resolved file it read. Project registration uses those captured bytes even if the file or its link changes during review.

GenBank intake normalizes ORIGIN letters to uppercase. A `ds-DNA` declaration establishes duplex strand state. Bare `DNA` leaves that state unknown. Missing topology stays unknown. The snapshot preserves feature order, per-part strands and locations, repeated qualifiers, ordered citations with ranges and separate record-level cross-references. Fuzzy and remote locations can be inspected. A between-base site across a remote origin requires the other record’s length and topology, so intake reports that case as unsupported. Only resolved local intervals support exact sequence selection.

For a standalone sequence or a saved project record, use **File → Export sequence…** to review the exchange file in the desktop. The top bar's **Export figure…** (or **File → Export sequence figure…**) saves the selected map or tracks as SVG, PNG, or PDF. PDF fits the whole figure on one vector page. Very long tracks scale proportionally to fit a maximum page dimension of 200 inches. The Python writer also accepts revisions directly. The following example lets the caller review a staged annotated copy before publication.

```python
from pathlib import Path
from openplasmid.io.formats import readSequence, writeSequence

source = Path("databases/plasmids/maps/pBH4-His-SUMO-GFP-LPETGG.gb")
revision = readSequence(source).records[0]

def approveExport(report):
    print(report.destinationPath, report.emittedName)
    for message in (*report.warnings, *report.serializationDetails):
        print(message)
    return input("Publish this export? [y/N] ").strip().lower() == "y"

result = writeSequence(revision, "GFP-copy.gb", confirm=approveExport)
```

GenBank reopens staged DNA and checks topology, feature locations and supported annotation fields. The report identifies the emitted LOCUS, changed letter case, placeholder fields and omitted multi-range citation coordinates. A remote between-base site such as `REF.1:10^11` keeps its accession and adjacent coordinates, including when the local circle is 10 bases long. The desktop review lists each feature that would be omitted because GenBank cannot represent its unresolved strand. The Python writer requires explicit opt-in through `omitUnstrandedFeatures=True` and a confirmation callback for the same behavior. FASTA preserves the exact letters. By default, an unchanged FASTA intake keeps its full header and a renamed or annotated record uses its revision name. Pass `header=` to choose another header. Text preserves the letters only. Review the report for inferred molecule type and omitted annotations, topology, primer records and history. A source or protected managed path cannot serve as the export destination. Cancellation or a failed validation leaves any earlier destination intact.

GenBank export generates an identifier for DNA imported from a plain-text file or paste. The fidelity review shows the emitted identifier. The project retains the original source identifier and captured bytes. Local round trips use the installed Biopython release; independent re-export by proprietary SnapGene builds remains unverified.

## Save and reopen a project

Use the desktop project controls to create or choose a project, save an imported record under a unique name, and open a named or exact source revision. Preferred display names are project metadata.

The Python repository stores an accepted import, its ordered records, and the exact input bytes inside a portable directory. Keep the original request ID when retrying an action. Generate a fresh request ID for each new action.

```python
from pathlib import Path
from uuid import uuid4

from openplasmid.io.formats import readSequence
from openplasmid.storage.projects import ProjectRepository

project = ProjectRepository.create(Path("MyProject"))
capture = readSequence("openplasmid/data/examples/synthetic_circular.dna")
intake = project.acceptImport(capture, requestId=str(uuid4()))
saved = project.saveRevision(intake.records[0], "Reference circle", requestId=str(uuid4()))

reopened = ProjectRepository.open("MyProject")
original = reopened.getRevision(intake.records[0].revisionId)
named = reopened.getNamedRevision("Reference circle")
assert original.recordId == named.recordId == saved.recordId
assert reopened.getArtifactBytes(intake.source.artifactId) == capture.captureBytes
backup = reopened.backup("MyProject-backup")
```

For a first save from a standalone read, pass `capture=capture` to `saveRevision` with the selected revision. It registers the batch and the first named root together. Names are trimmed and compared with Unicode case folding. An ordinary file reopen with the same origin, bytes and interpretation returns the intake revision, even after naming the root. A new origin, changed bytes, changed interpretation or deliberate independent intake has its own occurrence. Equal bytes share the managed file. Use `listSavedNames()` to discover saved constructs and `listIntakes()` followed by `getIntake(artifactId)` to retrieve an ordered batch without its external path.

Use `findMatchingIntake(capture)` to check whether the project knows a capture before publishing a new import. `listReopenableRevisions()` lists named and captured source snapshots for exact reopening. For a known record ID, `getSavedRevision(recordId)` resolves its named snapshot and `getOriginalName(recordId)` returns the name on its first stored revision. `getPreferredName(recordId)`, `setPreferredName(recordId, name)` and `clearPreferredName(recordId)` manage optional display metadata. `saveRevision(..., preferredName=...)` can carry a standalone preference into the first save transaction. Omitting the argument preserves an existing preference. For a standalone independent occurrence, pass `independent=True` along with the capture.

Reading a stored revision cross-checks its revision ID, record ID, source artifact ID, source ordinal and content digest against its saved payload. A mismatch raises `ProjectError` even when another process changed the index after the project was opened. This check also applies when retrieving an intake or a saved revision by name.

The project stores the Sequence preview code and the explicit annotated-CDS override by record ID. Read them with `getGeneticCodePreference(recordId)`. An older project or an unset preference uses the annotated codes. A first save can carry the standalone choice through `saveRevision(..., geneticCodePreference=...)`.

Choose **File → Export sequence…** in the desktop or use `project.exportSequence(named, path, requestId=..., confirm=...)` to retain an exchange file and its fidelity report. For an imported source, accept its capture first. A manually created root can be retained as the source of an export. Use **Retry registration** or `project.retryExport(requestId)` to verify delivery against the chosen file when the project recorded an export intent. If the initial transaction failed before recording the request, start a new export. Missing or different bytes leave the request incomplete. A completed request returns its stored receipt even if the external file has moved. A verified delivery records the exact source revision and an artifact ID. Creation attribution requires evidence that the request installed the published file.

Move the complete project directory when relocating it. For a consistent backup of an active project, call `backup` with a new directory path outside the project. Retain that directory independently of the live project. To restore, copy it to a separate location and open the restored directory with `ProjectRepository.open`. Compare the database identity, linked payload hashes and exact record, revision, operation and output identities with the original project. The external input paths can be unavailable during restore. Back up project folders before upgrading OpenPlasmid, because newer analysis features advance the project schema transactionally and earlier versions may not reopen upgraded projects. A portable digest can retain a source hash and selected snapshot when the original file bytes are unavailable. [Data preservation](../databases/README.md#sharing-and-backup)

## Retrieve a registered original

With a project open, use **File → Retrieve original…** on a record that has a registered capture. Pick a destination folder for the original filename. OpenPlasmid verifies the stored bytes before publishing the full artifact. It preserves an existing file with the same name, and reports when a portable record has a source description but the original bytes are unavailable. Recovering a captured batch retains every record, formatting character and unsupported field present in the source. A clipboard capture has no disk filename and is recovered as `Pasted sequence.txt`. Use **Export sequence…** to serialize the selected revision in a chosen format.

## Exchange and project support

The following fields and limits apply to the current source checkout.

| Format or operation | Fields and limits | Examples and reference |
| --- | --- | --- |
| GenBank DNA intake and single-record export | Bases, declared topology and strand state, accession/version, feature order and parts, repeated qualifiers, cross-references and ordered citations. Export reports case normalization, generated or changed identifiers and omitted multi-range citation coordinates. Desktop export lists each omitted feature whose unresolved strand GenBank cannot represent. It requires approval before publishing the file. Intake rejects undefined sequences. | [GenBank exchange](#annotated-genbank-and-sequence-only-exports) |
| FASTA intake and single-record export | Full header, letter order and case, record order and distinct identities for duplicate headers. DNA, RNA or protein interpretation is inferred per record or explicitly selected. Structured annotations, topology, duplex ends and history fall outside the format. | [Reader and writer API](#available-interface) |
| Explicit text intake and single-record export | Python and desktop text intake require a selected alphabet. The desktop accepts typed files and explicit clipboard pastes. Grouping characters and line breaks require a normalization preview. The project preserves the original bytes and the chosen molecule type. Export carries the letters only. | [Input formats](#supported-inputs-and-fidelity) |
| SnapGene `.dna` intake and single-record export | One binary DNA record, declared topology, parsed features, ordered parts and supported qualifiers. Uncertain part order limits whole-feature extraction. The original file retains appearance, primer-library data and history. Binary export serializes DNA sequence, topology, annotated features, primer binding sites and synthetic notes with staged round-trip verification; exchange with a named SnapGene desktop build remains unverified. | [Example and expected features](../openplasmid/data/examples/README.md) |
| Retrieve a registered original | Recovers the complete verified project artifact under its captured filename. Rejects missing or invalid captures, managed project destinations and existing files. | [Retrieve an original](#retrieve-a-registered-original) |
| Intake and publication failures | Import requires a regular file at the selected path or its link target. Python defaults to 64 MiB and up to 200 records in a capture. A malformed later record rejects its entire batch. A canceled or failed export preserves the prior destination. Source paths and managed project artifacts are protected. | [Reader and writer API](#available-interface) |
| Native project and registered sequence delivery | The project stores exact named and source revisions, original bytes, annotation features, display preferences, user-reported parent links and named primer pairs. A pair can be renamed or deleted while earlier PCR runs keep their original member revisions. Registered GenBank, SnapGene `.dna`, FASTA and text deliveries keep the source revision, artifact ID and fidelity report. Replay uses the same request identity. | [Project API and example](#save-and-reopen-a-project) |
| Backup, restore and migration | Restore the complete SQLite store and linked artifacts with the originals unavailable. Verify hashes and exact IDs. Missing or damaged payloads, interrupted commits, conflicts and newer unsupported schemas produce diagnostics. The schema marker advances transactionally when a write uses a newer feature. Backups retain reported parent links and their order. | [Backup and restore](#save-and-reopen-a-project) |

## Verification and ownership

The distributed example maps and synthetic `.dna` fixture document expected round-trip fields and edge cases.
[SnapGene example and expected features](../openplasmid/data/examples/README.md)

The format adapter owns intake and exchange. The SnapGene adapter checks native feature and primer-site evidence. Sequence snapshots, feature projections and source descriptors have separate domain owners. [Format adapter](../openplasmid/io/formats.py) · [SnapGene adapter](../openplasmid/io/snapgene.py) · [Sequence snapshots](../openplasmid/domain/sequence.py) · [Feature projections](../openplasmid/domain/features.py) · [Source descriptors](../openplasmid/domain/provenance.py)

Keep original files and ignored evidence in the user's independent backup.
