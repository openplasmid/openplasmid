<div align="center">

<a href="https://openplasmid.org">
  <img src="openplasmid/data/icons/icon_openplasmid_gui.svg" alt="OpenPlasmid icon" width="84" height="84">
</a>

# OpenPlasmid

<p><strong>Free, offline molecular biology &amp; plasmid design software</strong></p>

<p>
  Plasmid maps, restriction digests, PCR simulation, virtual gels, sequence alignment, and circular and linear assembly —<br>
  <strong>free, 100% local, with zero accounts or license keys.</strong>
</p>

<br>

<p>
  <a href="https://openplasmid.org">
    <img src="https://img.shields.io/badge/Download_Free-openplasmid.org_%E2%86%92-0F62FE?style=for-the-badge&labelColor=0F172A" alt="Download OpenPlasmid free at openplasmid.org" height="40">
  </a>
</p>

<p>
  <a href="https://github.com/openplasmid/openplasmid/releases"><img src="https://img.shields.io/badge/release-v0.0.1-0F62FE?style=flat-square" alt="Release v0.0.1"></a>
  <a href="#download-and-install"><img src="https://img.shields.io/badge/platforms-macOS%2014.4%2B%20%7C%20Windows%2010%2F11-0F172A?style=flat-square" alt="macOS 14.4+ and Windows 10/11"></a>
  <a href="docs/installation/PRIVACY.md"><img src="https://img.shields.io/badge/privacy-100%25%20offline-0F172A?style=flat-square" alt="100% offline"></a>
  <a href="#python-api"><img src="https://img.shields.io/badge/python-3.12%2B-334155?style=flat-square" alt="Python 3.12+"></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/license-BSD%203--Clause-334155?style=flat-square" alt="BSD 3-Clause License"></a>
</p>

<p>
  <a href="https://openplasmid.org"><strong>openplasmid.org</strong></a>
  &nbsp;·&nbsp;
  <a href="#download-and-install">Download</a>
  &nbsp;·&nbsp;
  <a href="#features">Features</a>
  &nbsp;·&nbsp;
  <a href="#try-puc19">Try pUC19</a>
  &nbsp;·&nbsp;
  <a href="#workspace-gallery">Gallery</a>
  &nbsp;·&nbsp;
  <a href="#python-api">Python</a>
  &nbsp;·&nbsp;
  <a href="#frequently-asked-questions">FAQ</a>
  &nbsp;·&nbsp;
  <a href="#experiment-pdf-reports">PDF reports</a>
</p>

<br>

<a href="https://openplasmid.org">
  <img src="docs/images/openplasmid-tour.gif" alt="15-second walkthrough of OpenPlasmid showing plasmid maps, digests, PCR, alignments, virtual gels, assembly, and history" width="100%">
</a>

<p><sub>Linked circular maps, restriction digests, PCR primers, alignments, virtual gels, assembly planning, and history — all offline.</sub></p>

</div>

---

## Why OpenPlasmid?

<table>
  <tr>
    <td width="50%" valign="top">
      <strong>Free</strong><br>
      Unlimited use for students, academic labs, non-profits, and commercial R&amp;D. Zero seat limits or paywalls.
    </td>
    <td width="50%" valign="top">
      <strong>No accounts or license keys</strong><br>
      Download, install, and open your plasmids immediately. No sign-ups, trials, or activation servers.
    </td>
  </tr>
  <tr>
    <td width="50%" valign="top">
      <strong>100% local DNA privacy</strong><br>
      Sequences, primers, digests, and SQLite project folders stay strictly on your computer. Zero telemetry.
    </td>
    <td width="50%" valign="top">
      <strong>Open engine &amp; standard formats</strong><br>
      BSD 3-Clause Python engine, independent open catalogues, GenBank/FASTA/read-only <code>.dna</code>, and SVG, PNG, or PDF figure exports.
    </td>
  </tr>
</table>

---

<a id="install-and-launch"></a>

## Download and install

Get official macOS and Windows installers — along with visual guides and updates — at **[openplasmid.org](https://openplasmid.org)**.

<p align="center">
  <a href="https://openplasmid.org">
    <img src="https://img.shields.io/badge/Get_OpenPlasmid-openplasmid.org_%E2%86%92-0F62FE?style=for-the-badge&labelColor=0F172A" alt="Get OpenPlasmid at openplasmid.org" height="36">
  </a>
  &nbsp;
  <a href="https://github.com/openplasmid/openplasmid/releases">
    <img src="https://img.shields.io/badge/GitHub_Releases-v0.0.1-334155?style=for-the-badge&labelColor=1E293B" alt="GitHub Releases v0.0.1" height="36">
  </a>
</p>

| Platform | Requirement | Installer |
| :--- | :--- | :--- |
| **Mac (Apple Silicon)** | macOS `14.4+` · M-series (`arm64`) | `OpenPlasmid-0.0.1-macOS-arm64.dmg` |
| **Mac (Intel)** | macOS `14.4+` · Intel (`x86_64`) | `OpenPlasmid-0.0.1-macOS-x86_64.dmg` |
| **Windows (64-bit)** | Windows `10` or `11` (`x64`) | `OpenPlasmid-0.0.1-Windows-x64-Setup.exe` |

> [!TIP]
> **Not sure which Mac installer to pick?** Click **Apple menu () → About This Mac**: **Chip: Apple M-series** uses Apple Silicon (`arm64`); **Processor: Intel** uses Intel (`x86_64`).

<a id="macos-blocks-openplasmid-on-first-launch"></a>

<details>
<summary><strong>First-launch tips (macOS Gatekeeper, Windows SmartScreen &amp; SHA-256 verification)</strong></summary>

Early `0.0.1` desktop installers ship unsigned while signing certificates are being finalized. Verify the matching `-SHA256SUMS.txt` file first, then approve the one-time OS prompt:

- **macOS:** Drag **OpenPlasmid** into **Applications**, try opening it once, then go to **System Settings → Privacy &amp; Security → Security → Open Anyway**.
  ```sh
  shasum -a 256 -c OpenPlasmid-0.0.1-macOS-arm64-SHA256SUMS.txt   # or x86_64
  ```
- **Windows:** In SmartScreen, click **More info → Run anyway** to run Setup.
  ```powershell
  Get-FileHash .\OpenPlasmid-0.0.1-Windows-x64-Setup.exe -Algorithm SHA256
  ```
- **Upgrading:** Quit OpenPlasmid and back up project folders before installing a newer version. Local settings stay intact automatically. See the [Installation Guide](docs/installation/README.md) for full details.

</details>

---

<a id="what-you-can-do"></a>

## Features

The desktop gallery follows an annotated record through the eight workflow tabs. The top row holds open records and the row beneath it selects the workflow.

- **Plasmid Maps & Sequence** — Linked circular and linear maps, scrollable bases, translations, ORF scanning, motif search, and right-click annotation editing.
- **Restriction Digest** — **260** canonical commercial enzymes + **395** aliases (independent of NEB REBASE), exact 5′/3′/blunt ends, and Dam-methylated `DpnI`.
- **PCR & Primer Design** — Automated primer design, 5′ cloning tails (restriction, Golden Gate, Gibson), mutagenesis oligos, **SantaLucia nearest-neighbor** `Tm` / `ΔTm`, hairpin and dimer checks, and predicted amplicons.
- **Virtual Gel** — Compare digest and PCR lanes beside **12 built-in DNA ladders**; click any band to inspect every fragment.
- **Sequence Alignment** — Pairwise DNA/RNA/protein alignment and 3–9 sequence multiple alignment powered by bundled **Kalign 4**.
- **Assembly, History & Exports** — Circular & linear restriction-ligation assembly (with auto-orientation and multi-orientation support), interactive multi-parent construct history (with Markdown summaries, JSON provenance, and diagram export), portable **SQLite** projects, and **SVG**, **PNG**, and **PDF** figure exports.
- **[Gibson / HiFi](#gibson)** — Follow ordered parts around a circular or linear construct map. Inspect junctions, reading frames, and the contribution of each part before exporting a sequencing reference.
- **[Sequencing](#sequencing)** — Compare ABI chromatograms with a reference and review discrepancies alongside base quality and mapped read depth. FASTQ tools summarize read quality and can produce a whole-plasmid consensus, annotated record, synthetic trace, and quality report.

### Following a Gibson construct into Sequencing and History

Once a design is complete, **Export for Sequencing…** writes the expected construct as annotated GenBank or FASTA. Open the reference in **Sequencing** alongside the returned reads to compare calls at the same coordinates. The design’s **Export PDF…** captures the prediction for later review.

**Save Construct…** opens the product in Sequence. With a project active, it also saves the named construct. When its source parts are named revisions in that project, **View in History** lets you follow the saved parent links.

### Working with multiple records

- **Open related files together.** Drop a selection onto the window or use **File → Open sequence…**. Matching reference and trace files can open together. Use **File → Import independent copy…** when you want a separate editing copy. [File import and companion matching](docs/importing_sequences.md)
- **Keep selected digest products.** In **Digest fragments**, check the products you want and click **Open selected (N)**. The dialog closes and each checked fragment opens in its own sequence tab with its recorded ends and inherited annotations. [Construct and sequence annotations](docs/construct_annotations.md)
- **Keep a record beyond the session.** A local project stores named revisions, original imports, and saved analysis history. When a close affects another workflow or unsaved material, review the close dialog before proceeding. Use **File → Back Up Project…** to make a portable copy. [Saving and reopening projects](docs/importing_sequences.md#save-and-reopen-a-project)

### Try pUC19

1. Open the example file in OpenPlasmid Desktop and select **MCS** in the Sequence feature list. The map and base tracks highlight the same 57-base region. [pUC19 GenBank file](databases/plasmids/maps/pUC19.gb)
2. In the **Digest** sidebar, search for **EcoRI** and click **Digest**. The result shows one predicted linear fragment from the circular source.
3. Choose **Export experiment PDF…** in the result dialog to save the map, fragment table, and gel together. [Compare with the illustrated report below](#experiment-pdf-reports)
4. Choose **Add digest to Gel** to inspect the band alongside a ladder, or check the fragment and choose **Open selected** to inspect it in its own sequence tab.

**Open design example** on the desktop start screen opens the bundled 4,500 bp reporter, which has its own map and digest pattern.

---

<a id="workspace-gallery"></a>

## Workspace gallery

Select a screenshot to open it at full resolution.

### Sequence

Selecting the 57-base multiple cloning site (MCS) in pUC19 highlights the same region on the circular map and in the sequence tracks. [Try pUC19](#try-puc19)

<p align="center">
  <a href="docs/images/sequence-workspace.png"><img src="docs/images/sequence-workspace.png" width="880" alt="The pUC19 Sequence workspace with MCS highlighted on the circular map and in the base tracks."></a>
</p>

<a id="digest-and-pcr"></a>
<a id="alignment-and-gel"></a>

### Restriction digest and gel

<a id="restriction-digest"></a>

**Restriction digest.** The selected pUC19 fragment connects the cut map to the fragment ends, 5′ or 3′ overhangs, inherited features, and expected band. The catalogue lists 260 commercial enzymes and 395 searchable aliases. [Enzyme catalogue and simulation limits](databases/enzymes/README.md#digest-evidence)

<a id="gel"></a>

**Gel.** The digest and PCR lanes share a scale with the ladder. Select a band to identify its contributors or use **Fit band range** to reveal off-scale fragments. [Guide to the 12 DNA ladders](databases/ladders/README.md#supported-size-previews)

<p align="center">
  <a href="docs/images/digest.png"><img src="docs/images/digest.png" width="400" alt="Restriction digest result with a selected fragment on the source map, its end details, and predicted gel."></a>
  <a href="docs/images/gel.png"><img src="docs/images/gel.png" width="400" alt="Gel workspace comparing digest fragments and a PCR product alongside a DNA size ladder."></a>
</p>

### PCR and alignment

<a id="pcr"></a>

**PCR.** The GFP example shows the predicted amplicon alongside the primer quality metrics. The workspace covers optional 5′ tails, melting temperatures (Tm and ΔTm), hairpins, and primer dimers.

<a id="alignment"></a>

**Alignment.** The pairwise view places mismatches and amino-acid changes at their original coordinates. Alignment supports DNA, RNA, and protein records, Kalign 4 alignments of 3–9 sequences, and aligned FASTA export.

<p align="center">
  <a href="docs/images/pcr.png"><img src="docs/images/pcr.png" width="400" alt="PCR workspace with the predicted GFP amplicon and the primer quality review."></a>
  <a href="docs/images/alignment.png"><img src="docs/images/alignment.png" width="400" alt="Alignment of plasmid regions with mismatches and amino-acid changes at their source coordinates."></a>
</p>

### Assembly and history

<a id="assembly"></a>

**Assembly.** The circular schematic shows the pUC19 backbone, GFP insert, and junctions beside a live preview of the 3,428 bp product. The same view supports linear schematics, sticky or blunt ends, and automatic part orientation. Add parts from the source drawer or the schematic’s **+** control, then save the result with its parent records.

<a id="history"></a>

**History.** The diagram follows the saved pUC19-GFP construct to its source plasmids. Role badges and contribution bars show what each parent supplied. For a saved digest, amplicon, or assembly, History also tracks features across the circular origin and records junction and primer details. Export a cloning summary as Markdown, provenance as JSON, or a diagram as SVG, PNG, or PDF.

<p align="center">
  <a href="docs/images/assembly.png"><img src="docs/images/assembly.png" width="400" alt="Assembly view with the pUC19 backbone, GFP insert, and the circular product preview."></a>
  <a href="docs/images/history.png"><img src="docs/images/history.png" width="400" alt="Construct ancestry linking pUC19-GFP to its digested backbone, reporter insert, and source plasmids."></a>
</p>

### Gibson

The blue vector (P1) and green reporter insert (P2) form a 4,500 bp circle. The J1 and J2 labels correspond to the two entries in the workspace’s junction table. [Open the full Gibson workspace](docs/images/gibson-workspace.png)

<p align="center">
  <a href="docs/images/gibson-reporter-map.svg"><img src="docs/images/gibson-reporter-map.svg" width="680" alt="Circular reporter map with blue vector P1 and green insert P2 meeting at junctions J1 and J2."></a>
</p>

### Sequencing

In a simulated read of the same construct, the highlighted call is **T** where the reference has **C**. The red and blue peaks overlap, and the short quality bar marks the lower-confidence call (Phred Q17). [Open the full Sequencing workspace](docs/images/sequencing-workspace.png)

<p align="center">
  <a href="docs/images/sequencing-call-detail.png"><img src="docs/images/sequencing-call-detail.png" width="680" alt="Sequencing trace with the reference C above the called T, overlapping blue and red peaks, and a short red quality bar."></a>
</p>

### Share publication-ready figures

The figure exporter previews the graphic at the chosen dimensions. This vector export shows the 57 bp MCS selected in the pUC19 workspace. Open the SVG to inspect individual labels at any zoom.

<p align="center">
  <a href="docs/images/pUC19.svg"><img src="docs/images/pUC19.svg" width="600" alt="Exported circular pUC19 map with the 57 bp multiple cloning site highlighted."></a>
</p>

---

<a id="supported-file-formats"></a>

## Supported formats & catalogues

| Format | Extensions | Support |
| :--- | :--- | :--- |
| **GenBank** | `.gb`, `.gbk` | Import & export (topology, features, strands, qualifiers, citations) |
| **FASTA** | `.fasta`, `.fa`, `.fas`, `.fna`, `.faa`, `.frn` | Import & export DNA, RNA, protein, and aligned records |
| **Plain text** | `.txt` or clipboard paste | Import & export typed DNA, RNA, or protein sequences |
| **Binary `.dna`** | `.dna` | Read-only import; original files stay untouched |
| **ABI chromatogram** | `.ab1`, `.abi` | Import or export base calls, channel signals, orientation, and quality scores |
| **FASTQ** | `.fastq`, `.fq`, `.fastq.gz`, `.fq.gz` | Inspect reads, export quality statistics, and review a consensus and its quality report |
| **Experiment reports** | `.pdf` | Export results with their figures and tables. [Report contents and example](#experiment-pdf-reports) |
| **Figures & Projects** | `.svg`, `.png`, `.pdf`, local SQLite folders | Publication figures and portable projects with full history |

**Included open catalogues:** [260 Restriction Enzymes (+395 aliases)](databases/enzymes/README.md) · [12 DNA Size Ladders](databases/ladders/README.md) · [Feature Fingerprints](databases/features/README.md) · [Example Plasmids (`pUC19`, GFP reporters)](databases/plasmids/README.md) · [Format Fidelity Guide](docs/importing_sequences.md)

---

<a id="python-api"></a>

## Python scientific engine

Use the **BSD 3-Clause** Python `3.12+` library directly in scripts or notebooks (zero Qt dependencies required):

```python
from pathlib import Path
from openplasmid.io.formats import readSequence
from openplasmid.operations.restriction import digestRestriction
from openplasmid.storage.catalogues import RestrictionCatalogue

plasmid = readSequence(Path("databases/plasmids/maps/pUC19.gb")).records[0]

with RestrictionCatalogue(Path("databases/enzymes/restriction_enzymes.sqlite3")) as catalogue:
    digest = digestRestriction(plasmid, catalogue, ["EcoRI", "HindIII"])

print([(f.referenceLength, f.leftEnd.overhangSequence) for f in digest.fragments])
# [(55, 'AGCT'), (2639, 'AATT')]
```

<details>
<summary><strong>Install from source (Python 3.12) &amp; build the offline enzyme catalogue</strong></summary>

```sh
git clone https://github.com/openplasmid/openplasmid.git
cd openplasmid
python3.12 -m venv .venv
source .venv/bin/activate                      # Windows: .\.venv\Scripts\Activate.ps1
python -m pip install -r docs/installation/requirements.txt
python -m databases.enzymes.build_catalogue --output databases/enzymes/restriction_enzymes.sqlite3
```

See the [Installation Guide](docs/installation/README.md) for Conda setup and wheel builds, or the [Python Engine Guide](docs/development.md) for the module overview.

</details>

<details>
<summary><strong>More Python examples (PCR primer design &amp; SVG map rendering)</strong></summary>

**Design PCR primers &amp; simulate amplification (`bla / AmpR`):**
```python
from pathlib import Path
from openplasmid.io.formats import readSequence
from openplasmid.operations.primer_design import designPcrPrimers
from openplasmid.operations.pcr import simulatePcr

plasmid = readSequence(Path("databases/plasmids/maps/pUC19.gb")).records[0]
pair = designPcrPrimers(plasmid, 884, 1745)[0]
run = simulatePcr(plasmid, pair.forward, pair.reverse)

print(f"F: {pair.forward.sequence} ({pair.forwardTmC:.1f} °C)")
print(f"R: {pair.reverse.sequence} ({pair.reverseTmC:.1f} °C) | Amplicon: {run.products[0].sizeBp} bp")
# F: ATGAGTATTCAACATTTCCGTGTC (59.9 °C)
# R: TTACCAATGCTTAATCAGTGAGG (59.0 °C) | Amplicon: 861 bp
```

**Export a vector SVG circular plasmid map:**
```python
from pathlib import Path
from openplasmid.application.session import DocumentSession
from openplasmid.io.formats import readSequence
from openplasmid.rendering.maps import plasmidMapSvg

plasmid = readSequence(Path("databases/plasmids/maps/pUC19.gb")).records[0]
Path("pUC19_map.svg").write_text(plasmidMapSvg(DocumentSession(plasmid)), encoding="utf-8")
```

</details>

---

## Frequently asked questions

<details>
<summary><strong>Is OpenPlasmid really free for both academia and industry?</strong></summary>

Yes — free for students, academic labs, teaching, non-profits, and commercial R&amp;D, with zero accounts, license keys, or seat limits. See [openplasmid.org/pledge](https://openplasmid.org/pledge/).

</details>

<details>
<summary><strong>Does OpenPlasmid upload my DNA or collect telemetry?</strong></summary>

**No.** Zero accounts, analytics, crash telemetry, or sequence uploads. Desktop builds optionally check `https://openplasmid.org/releases/latest.json` for new versions on startup (turn it off via **Help → Check for updates automatically on startup** or `OPENPLASMID_DISABLE_UPDATE_CHECK=1` to run with zero network requests). Read [PRIVACY.md](docs/installation/PRIVACY.md).

</details>

<details>
<summary><strong>Should I double-check predictions before bench work?</strong></summary>

**Yes — always.** OpenPlasmid is research and educational software provided **"AS IS"** without warranty ([Terms of Use](docs/installation/TERMS.md)). Always independently verify sequences, primers, reading frames, and overhang ends before ordering oligos or reagents.

</details>

<details>
<summary><strong>How do I report a bug or request a feature?</strong></summary>

Open a ticket at [GitHub Issues](https://github.com/openplasmid/openplasmid/issues) or email [`service@openplasmid.org`](mailto:service@openplasmid.org). Please avoid posting confidential sequences on public GitHub Issues.

</details>

---

<div align="center">

<p>
  <a href="https://openplasmid.org">
    <img src="https://img.shields.io/badge/Visit-openplasmid.org_%E2%86%92-0F62FE?style=for-the-badge&labelColor=0F172A" alt="Visit openplasmid.org" height="36">
  </a>
</p>

<p>
  <a href="https://openplasmid.org">Website &amp; Guides</a> ·
  <a href="docs/installation/README.md">Installation</a> ·
  <a href="docs/importing_sequences.md">Formats &amp; Projects</a> ·
  <a href="databases/README.md">Reference Catalogues</a> ·
  <a href="docs/development.md">Python Guide</a> ·
  <a href="docs/licensing.md">Licensing &amp; Privacy</a>
</p>

<p><sub>Created and maintained by <a href="https://openplasmid.org/developer/">Luis Aguilera, PhD</a> (<a href="https://github.com/luisub">@luisub</a>) · <a href="mailto:service@openplasmid.org">service@openplasmid.org</a></sub></p>

</div>

## License

Copyright (c) 2026 OpenPlasmid. Repository source code is licensed under the **[BSD 3-Clause License](LICENSE)**. Compiled desktop installers are free under the [Terms of Use](docs/installation/TERMS.md). Third-party libraries (**LGPLv3** Qt 6 / PySide6 / Shiboken6, **Apache-2.0** Kalign 4) and open datasets (**MIT**, **CC BY 4.0**, **CC0 1.0**) retain their own licenses ([Data Notices](docs/installation/DATA-NOTICES.md)). Provided **"AS IS"** without warranty.

[License](LICENSE) · [Terms of Use](docs/installation/TERMS.md) · [Privacy Notice](docs/installation/PRIVACY.md) · [Data Notices](docs/installation/DATA-NOTICES.md)

---

## Experiment PDF reports

Use **Export experiment PDF…** (shown as **Export PDF…** in compact toolbars) to save the selected result with its figures, tables, and recorded context. For a single map, gel, alignment, or ancestry diagram, use its figure or diagram export and choose SVG, PNG, or PDF.

| Where to export | What the experiment PDF contains |
| --- | --- |
| **Sequence → Digest** · digest result dialog | The source map and cut sites, fragment sizes and coordinates, left and right ends, inherited features, and predicted gel. |
| **PCR** · completed run or its result dialog | Template and primer records, binding evidence, predicted products, assay checks, and available amplicon and gel figures. |
| **Assembly** · current candidate or selected saved construct | The selected outcome, part contributions and orientations, junctions, source records, and available product map and verification gel. |
| **Gibson** · completed design | The annotated construct map, contributing fragments, junction and reading-frame review, oligo tables, predicted gel, and design warnings. The report includes the mix calculation when available. |
| **History** · Ancestry, Reported parents, or Source attribution | The focal sequence, genealogy diagrams, available source snapshots, and evidence for each recorded or manually reported relationship. |

### Example report for pUC19

One EcoRI cut opens the 2,686 bp plasmid into a single linear fragment. The three pages show the cut map, the fragment ends and inherited annotations, and the predicted gel band, in that order.

[![Three pages of the pUC19 digest report, showing the EcoRI cut map, the fragment ends and inherited annotations, and the predicted 2,686 bp gel band.](docs/images/experiment-report-preview.png)](docs/reports/pUC19-digestion.pdf)

**[Read the full pUC19 report (PDF)](docs/reports/pUC19-digestion.pdf)** · [Enlarge the preview (PNG)](docs/images/experiment-report-preview.png)
