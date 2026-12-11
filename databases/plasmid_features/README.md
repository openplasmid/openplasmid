# Plasmid feature library

This directory holds OpenPlasmid's curated offline sequence-bearing plasmid feature library used by `openplasmid.operations.plasmid_annotation` to annotate cloning landmarks (promoters, terminators, origins of replication, antibiotic resistance markers, tags, recombination sites, and universal sequencing primers). [Data index](../README.md) · [Data notices](../../docs/installation/DATA-NOTICES.md)

## Files

| Artifact | Purpose | File SHA-256 |
| :--- | :--- | :--- |
| [plasmid_features.sqlite3](plasmid_features.sqlite3) | Read-only schema-1 SQLite library containing 370 curated cloning features (`metadata` and `plasmid_features` tables) compiled from `manifests/` | `c65b91f603ee4047baf7fc997f52fafe252ef8036395bfacbf248368cbc229c6` |

## Sources and licenses

All 370 sequence-bearing entries are stored with explicit provenance and approved permissive terms (`339` `Public Domain`, `24` `CC0-1.0`, `7` `MIT`) in [manifests/](manifests/):

| Manifest | Category Coverage | Count | Provenance & Licenses |
| :--- | :--- | :---: | :--- |
| [01_origins.json](manifests/01_origins.json) | Origins & plasmid replication loci (`pUC`/`pMB1`, `ColE1`, `pBR322`, `p15A`, `pSC101`, `CloDF13`, `R6K gamma`, `f1`/`M13`, `SV40`, `EBV oriP`, yeast `2-micron`/`ARS`/`CEN`, `RK2`/`oriT`, `pBBR1`, `pVS1`) | 32 | INSDC/GenBank (`Public Domain`), [pUC19.gb](../plasmids/maps/pUC19.gb), [pBH4-His-SUMO-GFP-LPETGG.gb](../plasmids/maps/pBH4-His-SUMO-GFP-LPETGG.gb) (`CC0-1.0`), [pIAKA1s271_11_L30_01.gb](../plasmids/maps/pIAKA1s271_11_L30_01.gb) (`MIT`) |
| [02_selection_markers.json](manifests/02_selection_markers.json) | Antibiotic, auxotrophic, mammalian & counter-selection markers and regulators | 44 | INSDC/RefSeq (`Public Domain`), bundled `pUC19.gb`, Dryad `pBH4-*` (`CC0-1.0`), SB2CL `pIAKA1s271_11_L30_01.gb` (`MIT`) |
| [03_promoters.json](manifests/03_promoters.json) | Phage, bacterial (including Anderson `J23100`–`J23119`), mammalian, Pol III, yeast, plant & insect promoters/enhancers | 73 | INSDC/RefSeq & canonical consensus motifs (`Public Domain`), iGEM/SB2CL (`CC0-1.0`/`MIT`) |
| [04_reporters.json](manifests/04_reporters.json) | Fluorescent proteins (`EGFP`, `sfGFP`, `mNeonGreen`, `mCherry`, `mScarlet-I`, `tdTomato`, `mStayGold`, `miRFP670`, etc.) & bioluminescent/enzymatic reporters | 39 | INSDC/RefSeq (`Public Domain`), Dryad `pBH4-*` (`CC0-1.0`), SB2CL (`MIT`) |
| [05_viral_packaging.json](manifests/05_viral_packaging.json) | Lentiviral/retroviral LTRs, `RRE`, `cPPT`, `psi`, `VSV-G`, `WPRE`/`WPRE3`, `EMCV IRES`, introns, `AAV2` ITRs/Rep/Cap & `Ad5` packaging | 32 | INSDC/RefSeq (`Public Domain`) |
| [06_terminators_polya.json](manifests/06_terminators_polya.json) | Bacterial terminators, mammalian poly(A) signals (`SV40`, `bGH`, `hGH`, `rBG`, `HSV TK`), yeast/plant terminators & `cHS4` insulator | 28 | INSDC/RefSeq (`Public Domain`), iGEM/SB2CL (`CC0-1.0`/`MIT`) |
| [07_tags_fusions_signals.json](manifests/07_tags_fusions_signals.json) | Fusion partners (`SUMO`, `MBP`, `GST`, `TrxA`, `HaloTag`, `SNAP`/`CLIP`, `SpyCatcher`, inteins) & signal peptides | 36 | INSDC/RefSeq (`Public Domain`), Dryad `pBH4-*` (`CC0-1.0`) |
| [08_regulatory_recomb_transposons.json](manifests/08_regulatory_recomb_transposons.json) | Operators (`lacO`, `tetO`, `araO`, `CuO`), RBSs, `CRISPR` scaffolds, Cre/Flp/Gateway/Bxb1/phiC31 sites, transposons & MCS | 48 | INSDC/RefSeq & published consensus sites (`Public Domain`/`CC0-1.0`) |
| [09_universal_primers.json](manifests/09_universal_primers.json) | Universal sequencing & cloning primer landmarks | 38 | Verified against INSDC vector sequences & bundled `pUC19.gb` (`Public Domain`) |

## Query the database

Load all entries offline in Python via `loadPlasmidFeatureLibrary()`:

```python
from pathlib import Path
from openplasmid.operations.plasmid_annotation import loadPlasmidFeatureLibrary

entries = loadPlasmidFeatureLibrary(Path("databases/plasmid_features/plasmid_features.sqlite3"))
print(len(entries), sorted({entry.license for entry in entries}))
# 370 ['CC0-1.0', 'MIT', 'Public Domain']
```
