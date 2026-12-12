# Golden Gate ligase fidelity catalogue

This directory holds OpenPlasmid's read-only empirical T4 DNA Ligase overhang ligation frequency catalogue (`PRAGMA user_version = 1`), used for Golden Gate / Type IIS assembly fidelity scoring and overhang optimization. [Data index](../README.md) · [Data notices](../../docs/installation/DATA-NOTICES.md)

## Files

| Artifact | Purpose | File SHA-256 |
| :--- | :--- | :--- |
| [ligase_fidelity.sqlite3](ligase_fidelity.sqlite3) | Read-only schema-1 SQLite database containing four empirical Golden Gate cycling ligation matrices (`metadata`, `conditions`, and `condition_enzymes` tables) | `3eda52fc967fb5065013bcbcee7baf013989dc71aa4b27a52e0e80b02deb117b` |

## Sources and license

All count matrices are compiled exclusively from Supporting Information tables in:

- Pryor JM, Potapov V, Kucera RB, Bilotti K, Cantor EJ, Lohman GJS (2020), *Enabling one-pot Golden Gate assemblies of unprecedented complexity using data-optimized assembly design*, *PLOS ONE* 15(9): e0238592 ([DOI 10.1371/journal.pone.0238592](https://doi.org/10.1371/journal.pone.0238592)), licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

| Condition ID | Canonical Enzyme | Overhang Length | Isoschizomer Proxies | Source Table | Source `.xlsx` SHA-256 |
| :--- | :--- | :---: | :--- | :--- | :--- |
| `BsaI-HFv2` | `BsaI` | 4 bp (`256x256`) | `Eco31I`, `Bso31I` | S1 Table | `320dd058f3ca6372768c7ddfe9cda2a2ea2a076c4f86dd08587d8f295aae1d15` |
| `BsmBI-v2` | `BsmBI` | 4 bp (`256x256`) | `Esp3I` | S2 Table | `7c444e99e5e4d245461a892e8543a35c84987f93abcee7098de9d9d817237e94` |
| `BbsI-HF` | `BbsI` | 4 bp (`256x256`) | `BpiI` | S4 Table | `56143bb445e6d84bba646429402e0948793395269cc5d8ba0e80962c0cac6492` |
| `SapI` | `SapI` | 3 bp (`64x64`) | `LguI`, `BspQI` | S5 Table | `dfa2df906bd306e3971652c4b95d004818fdb8dd9e49f4522691959d28f537cb` |

Uncovered Type IIS enzymes (such as `PaqCI`/`AarI`, `BfuAI`, `BtgZI`, `BsmAI`, and `EarI`) return `fidelity = None` with an explicit missing-matrix notice rather than silently substituting another enzyme's matrix.
