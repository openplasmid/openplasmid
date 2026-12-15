# Working with the OpenPlasmid Python Engine

Run the commands below from the repository root folder, which contains `pyproject.toml`.

This repository contains version `0.0.5` of the **OpenPlasmid** Python bioinformatics library (`openplasmid/`), curated open reference catalogues (`databases/`), and documentation (`docs/`), licensed under the [BSD 3-Clause License](../LICENSE). Compiled macOS and Windows desktop installers are published free at [openplasmid.org/download](https://openplasmid.org/download/) and [GitHub Releases](https://github.com/openplasmid/openplasmid/releases).

[Installation guide](installation/README.md#install-from-a-checkout) · [File formats & project API](importing_sequences.md) · [Reference catalogues](../databases/README.md)

## Prepare a fresh checkout

1. Create a Python 3.12 virtual environment and install the runtime dependencies using the [checkout instructions](installation/README.md#install-from-a-checkout).
2. Build the local restriction enzyme SQLite catalogue offline from the bundled open `references.json`:
   ```sh
   .venv/bin/python -m databases.enzymes.build_catalogue --output databases/enzymes/restriction_enzymes.sqlite3
   ```
   [Enzyme catalogue setup and provenance](../databases/enzymes/README.md#rebuild-and-verify)
3. Verify your checkout with a quick offline digest check on `pUC19`:
   ```sh
   .venv/bin/python -c "from pathlib import Path; from openplasmid.io.formats import readSequence; from openplasmid.operations.restriction import digestRestriction; from openplasmid.storage.catalogues import RestrictionCatalogue; seq = readSequence(Path('databases/plasmids/maps/pUC19.gb')).records[0]; cat = RestrictionCatalogue(Path('databases/enzymes/restriction_enzymes.sqlite3')); print([f.referenceLength for f in digestRestriction(seq, cat, ['EcoRI', 'HindIII']).fragments]); cat.close()"
   ```

## Package structure

| Package / Directory | Responsibility |
| :--- | :--- |
| `openplasmid/domain/` | Immutable sequence revisions, features, primers, fragment geometry, and provenance models |
| `openplasmid/operations/` | Restriction digestion, PCR simulation, SantaLucia-NN primer design & structures, virtual gel sizing, ORF scanning, pairwise & Kalign 4 alignment, circular/linear ligation, Gibson/HiFi & Golden Gate / Type IIS assembly & Pryor et al. (2020) ligase fidelity, offline plasmid feature annotation, diagnostic digests, enzymatic end modifications, Sanger chromatogram alignment, FASTQ read quality, and history lineage |
| `openplasmid/rendering/` | Publication-ready SVG rendering for circular/linear plasmid maps, virtual gels, and alignments |
| `openplasmid/io/` | GenBank, SnapGene `.dna`, FASTA, plain text, and ABIF importers/exporters, Gibson/Golden Gate/WPS deliverables, and portable digestion/provenance reports |
| `openplasmid/storage/` | Portable local SQLite project repositories, backups, schema migrations, and catalogue readers |
| `openplasmid/application/` | Headless document, digest, PCR, alignment, assembly, Gibson, Golden Gate, sequencing, and workspace session managers |
| `databases/` | Open restriction enzyme definitions (`2026-12-05.2`), 370-part plasmid feature library, Pryor et al. (2020) Golden Gate ligase fidelity matrices, 12 DNA size ladders, feature fingerprints, and annotated example plasmids |

## Building a wheel locally

```sh
.venv/bin/python -m pip install "build>=1.2" "twine>=6.0"
.venv/bin/python -m build
.venv/bin/python -m twine check --strict dist/*
```

See [.github/workflows/verify.yml](../.github/workflows/verify.yml) for the exact continuous-integration checks run on Ubuntu and Windows.
