# Plasmid feature library

This directory holds OpenPlasmid's curated offline sequence-bearing plasmid feature library used by `openplasmid.operations.plasmid_annotation` to annotate cloning landmarks (promoters, terminators, origins of replication, antibiotic resistance markers, tags, recombination sites, and universal sequencing primers). [Data index](../README.md) · [Data notices](../../docs/installation/DATA-NOTICES.md)

## Files

| Artifact | Purpose | File SHA-256 |
| :--- | :--- | :--- |
| [plasmid_features.sqlite3](plasmid_features.sqlite3) | Read-only schema-1 SQLite library containing 30 curated cloning features (`metadata` and `plasmid_features` tables) | `7c933242a26bb308ed4e8c0dbde7524ffea0b4e34134e2f0500efd478751a9f8` |

## Sources and licenses

| Group | Count | License | Provenance |
| :--- | :---: | :--- | :--- |
| Canonical promoters, terminators, operators & primer landmarks | 14 | `Public Domain` | Standard molecular biology consensus motifs (`T7`/`T3`/`SP6`/`lac`/`tac`/`trc` promoters, `lacO`, `T7`/`SV40`/`bGH` terminators, `M13-fwd`/`M13-rev`, `loxP`, `FRT`) |
| `pUC19` cloning landmarks | 4 | `Public Domain` | Extracted from bundled [pUC19.gb](../plasmids/maps/pUC19.gb) (`M77789.2`) |
| `pBH4-*` expression vector landmarks | 5 | `CC0-1.0` | Extracted from bundled Dryad maps [pBH4-His-SUMO-GFP-LPETGG.gb](../plasmids/maps/pBH4-His-SUMO-GFP-LPETGG.gb) and [pBH4-MBP-TeCH.gb](../plasmids/maps/pBH4-MBP-TeCH.gb) (Weeks et al.) |
| `pIAKA1s271_11_L30_01` synthetic biology landmarks | 7 | `MIT` | Extracted from bundled SB2CL map [pIAKA1s271_11_L30_01.gb](../plasmids/maps/pIAKA1s271_11_L30_01.gb) ([SB2CL-LICENSE.txt](../plasmids/maps/SB2CL-LICENSE.txt)) |

## Query the database

Load all entries offline in Python via `loadPlasmidFeatureLibrary()`:

```python
from pathlib import Path
from openplasmid.operations.plasmid_annotation import loadPlasmidFeatureLibrary

entries = loadPlasmidFeatureLibrary(Path("databases/plasmid_features/plasmid_features.sqlite3"))
print(len(entries), sorted({entry.license for entry in entries}))
# 30 ['CC0-1.0', 'MIT', 'Public Domain']
```
