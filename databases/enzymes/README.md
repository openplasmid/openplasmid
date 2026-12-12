# Restriction enzyme catalogue

Choose the setup that matches your installation. Compiled desktop installers bundle `restriction_enzymes.sqlite3` read-only directly; Python wheel installs build the catalogue in the user cache on first use (`enzymes-open-v1-2026-12-05.2/`). A source checkout uses the database under `databases/enzymes/`. [Installation and retry steps](../../docs/installation/README.md#reference-data)

The **OpenPlasmid Open Restriction Enzyme Catalogue (`release 2026-12-05.2`)** contains **260** curated canonical commercial restriction enzymes plus **395** searchable aliases (**321** active vendor exact isoschizomers and **74** discontinued/legacy names), compiled from open, permissively licensed sources: **TeselaGen Biotechnology, Inc.** (`@teselagen/sequence-utils`, MIT License, [TESELAGEN-LICENSE.txt](TESELAGEN-LICENSE.txt)), **UniProtKB** (`EC 3.1.21.4`, CC BY 4.0), **BRENDA** (`EC 3.1.21.4`, CC BY 4.0), and primary peer-reviewed biochemical characterizations. Methylation- and base-modification-distinct exact isoschizomers (such as `HpaII`/`MspI`, `DpnII`/`Sau3AI`, `BstYI`/`MflI`, `NgoMIV`/`KroI`, and `Fnu4HI`/`BisI`) remain separate canonical entries. **This catalogue is an independent open compilation and is not New England Biolabs' REBASE database.** [Scientific data index](../README.md)

## Files

| File | Purpose | Availability |
| --- | --- | --- |
| [references.json](references.json) | Curated canonical open-source enzyme definitions, alias mappings, citations, and suppliers (`2026-12-05.2`) | Checkout, desktop installers, wheel, and source distribution |
| [TESELAGEN-LICENSE.txt](TESELAGEN-LICENSE.txt) | MIT License notice for TeselaGen `@teselagen/sequence-utils` | Checkout, desktop installers, wheel, and source distribution |
| `restriction_enzymes.sqlite3` | Active read-only lookup database | Generated from `references.json`, excluded from Git |

In a source checkout or compiled desktop installer, the native **Enzymes** chooser and new digests load `restriction_enzymes.sqlite3` directly (bundled read-only in compiled installers, or from `databases/enzymes/` in a checkout). Python wheel installs build the same catalogue on first use from the bundled `references.json` in the user's cache, under `openplasmid/enzymes-open-v1-2026-12-05.2/`.

## Query the database

Run from the repository root in the project Python environment.

```python
from openplasmid.storage.catalogues import RestrictionCatalogue

with RestrictionCatalogue("databases/enzymes/restriction_enzymes.sqlite3") as catalogue:
    enzyme = catalogue.get("EcoRI")
    print(enzyme.recognitionSite, enzyme.cleavagePairs)
    print(catalogue.summary())
```

`get(name)` looks up an exact canonical enzyme name or alias case-insensitively (for example, `get("Kpn2I")` resolves to `BspEI` and `get("BalI")` resolves to `MscI`). `resolveAlias(name)` returns `(canonicalName, aliasKind)` for an alias or `None` for a primary enzyme. `search(text)` matches a literal name, alias, or motif substring. It accepts `commercialOnly`, `cleavageKnown`, `includeFlagged`, `limit` (1–1,000) and `offset`. The reader validates schema, integrity and cut-pair consistency when opening a database. A missing file raises `FileNotFoundError`. [Read-only Python API](../../openplasmid/storage/catalogues.py)

### Read the records

| SQLite table | Contents |
| --- | --- |
| `enzymes` | Canonical commercial enzyme name, `rebase_id` (`NULL` across all open records), open `source_url`, forward recognition motif, span, known-cleavage state and reported overhang |
| `cleavage_pairs` | One or two pairs of strand-cut offsets for enzymes with known cleavage |
| `enzyme_aliases` | Case-insensitive alias mapping (`alias_name` → `canonical_name`, `alias_kind` in `isoschizomer` / `discontinued`) |
| `suppliers`, `enzyme_suppliers` | Commercial availability category (`STD` / `LIT`) |
| `data_issues` | Recorded source discrepancy for `TspRI` (`overhang_mismatch`; alias `TscAI`) |
| `metadata` | Source release (`2026-12-05.2`), attribution, license texts, schema and coordinate conventions |

Cut offsets on both strands are zero-based boundaries measured from the left edge of the forward 5′→3′ motif. EcoRI recognizes `GAATTC` and has top and bottom offsets of 1 and 5. Offsets can lie outside a motif. Alternative motifs use `|`, and the source span is stored separately. `TspRI` (alias `TscAI`) retains conflicting reported overhang lengths and cut positions from technical datasheets. The catalogue covers recognition and cut geometry. Reaction conditions and experimental digestion performance require separate evidence.

The native **Enzymes** chooser shows each definition’s recorded cut pairs, the number of definite recognition occurrences on the active record and the breaks predicted by the selected model. Searching by either a canonical name or any active/discontinued alias (such as `Kpn2I`, `BshTI`, `BalI`, or `PinAI`) surfaces the canonical enzyme and displays the matched alias inline. **No occurrences** requires a completed scan with neither a definite nor a possible match.

| Operation | Evidence and limits for Open Catalogue `2026-12-05.2` |
| --- | --- |
| Read-only lookup | Release checks cover all 260 canonical commercial records, 395 searchable aliases, commercial category tags (`STD` / `LIT`), paired-strand geometry, retained source discrepancy (`TspRI`), literal search and pagination. See [Query the database](#query-the-database). |
| Virtual digestion | Engine 10 models 252 canonical entries on ordinary sequence inputs, including the 11 commercial enzymes with two cut pairs. `DpnI` (alias `MalI`) has an explicit Dam-methylated model; 7 additional modification-dependent enzymes retain substrate diagnostics. Historical replay remains supported for recorded engines 1–9, and the reader keeps the original database values for every entry. |

## Sources and distribution

Of **260** canonical commercial enzymes in `2026-12-05.2`, all **260** have known cleavage (**271** cut pairs, including **11** two-pair Type IIB enzymes), **125** are tagged `STD` (standard core laboratory cloning panel), **135** are tagged `LIT` (specialized commercial reagents), and **1** (`TspRI`, alias `TscAI`) retains a documented datasheet `overhang_mismatch` flag. **395** exact-isoschizomer and discontinued aliases (**321** active vendor isoschizomers + **74** discontinued/legacy names) map to their canonical entries in `enzyme_aliases`. Unknown-cleavage, non-commercial-only entries (`SnaI`, `AvaIII`, `AbaUMB2I`, `HauII`, `PabI`), and ultra-short/degenerate 5mC/5hmC-only Type IIM entries (`AbaSI`, `MspJI`, `FspEI`, `SgeI`, `SgrTI`, `LpnPI`) were excluded from the active catalogue so maps and menus stay readable and focused on practical cutters. Every `rebase_id` is `NULL`, and every `source_url` points strictly to open, non-NEB references (UniProtKB, PubMed/DOI, TeselaGen MIT, or non-NEB vendor technical manuals).

### Digest evidence

The default model checks each captured definition against its pinned cleavage fingerprint (introduced in engine 7). For `TspRI` (alias `TscAI`), technical datasheet `MAN0012378` documents a 9-nt 3′ overhang matching the recorded cut offsets `(7, -2)`, while retaining the legacy 10-nt discrepancy flag. Engine 10 uses the 9-nt geometry from the cut offsets and discloses the discrepancy in the result.

Eight commercial entries with ≥4-bp effective specificity require modified DNA bases (`AoxI`, `BisI`, `BlsI`, `DpnI`, `GlaI`, `KroI`, `MteI`, `PcsI`) per published biochemical characterizations (SibEnzyme Type IIM papers and primary literature). The Dam option applies to the characterized GATC cutter `DpnI` (alias `MalI`). Other modification-dependent enzymes retain their substrate diagnostics. Engine 10 also preserves its safety guards for `PabI`, `HauII`, `SnaI`, and retired Type IIM entries and symmetric Dcm/host-methylation diagnostics when opening current, custom, or historical catalogues.

### Corroboration against historical snapshot

Before retiring the historical Biopython/REBASE snapshot, all **786** overlapping enzymes in the initial `2026-12-01.1` compilation were cross-checked against the historical database (100.0% agreement on recognition motif, strand-cut coordinates, overhang type, and overhang length, including all **200/200** enzymes in the frozen validation panel). Release `2026-12-05.2` curates that verified dataset to **260** canonical commercial entries plus **395** searchable aliases while keeping all **200/200** frozen validation panel cases passing offline.

## Rebuild and verify

Build the local checkout catalogue offline from `databases/enzymes/references.json`:

```sh
.venv/bin/python -m databases.enzymes.build_catalogue \
  --output databases/enzymes/restriction_enzymes.sqlite3
```

For a versioned snapshot with manifest and validation report in fresh directories:

```sh
catalogueBuildDir="$(mktemp -d)"
.venv/bin/python -m databases.enzymes.build_catalogue \
  --snapshot-dir "$catalogueBuildDir/snapshots/candidate-01" \
  --source-dir "$catalogueBuildDir/raw/open_references/candidate-01"
```

Confirm `databases/enzymes/references.json` SHA-256 and verify the built SQLite catalogue with `RestrictionCatalogue.summary()` before promoting any update.
