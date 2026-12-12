<div align="center">

<a href="https://openplasmid.org">
  <img src="openplasmid/data/icons/icon_openplasmid_gui.svg" alt="OpenPlasmid icon" width="84" height="84">
</a>

# OpenPlasmid

<p><strong>Free, offline desktop software &amp; open Python engine for plasmid design, cloning, and sequence verification</strong></p>

<p>
  Design constructs, simulate restriction digests and PCR, plan ligation, Gibson, or Golden Gate assemblies,
  verify sequencing reads, and export publication figures and lab-ready reports.<br>
  <strong>100% local and free</strong> — zero accounts, license keys, or cloud uploads.
</p>

<p>
  <a href="https://openplasmid.org/download/">
    <img src="https://img.shields.io/badge/Download_Free-openplasmid.org_%E2%86%92-0F62FE?style=for-the-badge&labelColor=0F172A" alt="Download OpenPlasmid free at openplasmid.org" height="40">
  </a>
</p>

<p>
  <a href="https://github.com/openplasmid/openplasmid/releases"><img src="https://img.shields.io/badge/release-v0.0.1-0F62FE?style=flat-square" alt="Release v0.0.1"></a>
  <a href="https://pypi.org/project/openplasmid/"><img src="https://img.shields.io/badge/PyPI-v0.0.1-0F62FE?style=flat-square" alt="PyPI v0.0.1"></a>
  <a href="https://doi.org/10.5281/zenodo.25061266"><img src="https://zenodo.org/badge/DOI/10.5281/zenodo.25061266.svg" alt="DOI 10.5281/zenodo.25061266"></a>
  <a href="#download-and-install"><img src="https://img.shields.io/badge/platforms-macOS%2014.4%2B%20%7C%20Windows%2010%2F11-0F172A?style=flat-square" alt="macOS 14.4+ and Windows 10/11"></a>
  <a href="docs/installation/PRIVACY.md"><img src="https://img.shields.io/badge/privacy-zero%20telemetry%20%7C%20local--first-0F172A?style=flat-square" alt="Zero telemetry, local-first"></a>
  <a href="#python-api"><img src="https://img.shields.io/badge/python-3.12%2B-334155?style=flat-square" alt="Python 3.12+"></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/license-BSD%203--Clause-334155?style=flat-square" alt="BSD 3-Clause License"></a>
</p>

<p>
  <a href="https://openplasmid.org"><strong>openplasmid.org</strong></a>
  &nbsp;·&nbsp; <a href="#desktop-tabs">Capabilities</a>
  &nbsp;·&nbsp; <a href="#workspace-gallery">Visual Tour</a>
  &nbsp;·&nbsp; <a href="#experiment-pdf-reports">Reports &amp; Figures</a>
  &nbsp;·&nbsp; <a href="#download-and-install">Install</a>
  &nbsp;·&nbsp; <a href="#python-api">Python</a>
  &nbsp;·&nbsp; <a href="#frequently-asked-questions">FAQ</a>
  &nbsp;·&nbsp; <a href="#developer">Developer</a>
</p>

<a href="docs/images/openplasmid-tour.gif">
  <img src="docs/images/openplasmid-tour.gif" alt="Walkthrough of OpenPlasmid desktop tools including plasmid maps, restriction digests, PCR primer design, virtual gels, Gibson and Golden Gate assembly, sequencing verification, and construct history" width="820">
</a>

<p><sub>One integrated desktop workspace for everyday cloning experiments — 100% local on macOS and Windows, with optional update checks you can turn off.</sub></p>

</div>

---

<a id="why-openplasmid"></a>
<a id="what-you-can-do"></a>
<a id="desktop-tabs"></a>
<a id="features"></a>
<a id="try-puc19"></a>

## Capabilities & bench tools

OpenPlasmid brings together nine dedicated workspaces in a single window so sequences, designs, and validation results stay connected from cloning plan to sequencing confirmation:

| Workspace | Experiments &amp; GUI tools available |
| :--- | :--- |
| [**Sequence**](#workspace-gallery) | Interactive circular and linear plasmid maps linked to double-stranded DNA and amino-acid translation tracks, open reading frame (ORF) scanning, motif search, custom feature annotations, and single- or multi-enzyme restriction digest previews. |
| [**PCR**](#pcr) | Automated primer pair design, 5′ cloning and homology tails, site-directed mutagenesis primers, template binding inspection, amplicon prediction, and oligo quality checks (`Tm`, `ΔTm`, hairpins, and primer dimers). |
| [**Gel**](#gel) | Multi-lane virtual agarose gel simulations comparing restriction digests, PCR amplicons, and untreated DNA side-by-side against **12 built-in DNA ladders**, with interactive band inspection. |
| [**Assembly**](#assembly) | Circular and linear restriction–ligation cloning with automatic insert orientation, sticky/blunt overhang junction validation, live product preview, and inherited annotations. |
| [**Gibson**](#gibson) | Seamless Gibson / HiFi cloning across PCR fragments, digested vectors, synthetic dsDNA fragments, and bridging oligos — complete with junction overlap &amp; reading-frame checks, oligo order tables, diagnostic digests, and reaction mix volumes. |
| [**Golden Gate**](#golden-gate) | One-pot Type IIS Golden Gate cloning across circular entry plasmids, PCR amplicons, synthetic dsDNA parts, and annealed oligo duplexes — with empirical Pryor et al. (2020) T4 ligase overhang fidelity scoring, internal-site domestication checks, oligo order sheets, and cycling reaction mix setup. |
| [**Sequencing**](#sequencing) | Sanger chromatogram (`.ab1`/`.abi`) alignment with four-color peak traces, base-quality profiles, coverage maps, and discrepancy navigation, alongside FASTQ read-quality summaries and whole-plasmid consensus assembly. |
| [**Alignment**](#alignment) | Pairwise and multi-sequence alignment across DNA, RNA, and protein records with coding-frame mismatch inspection and aligned FASTA export. |
| [**History**](#history) | Automatic multi-parent construct ancestry graphs linking cloned plasmids back to their parent digests, PCR products, and source vectors, plus reproducible run records and portable local project storage. |

---

<a id="workspace-gallery"></a>

## Visual tour

Click any workspace capture or vector figure to view it at full Retina resolution.

### 1. Sequence mapping, tracks & annotations

Explore circular or linear topology alongside synchronized DNA sequences, reading-frame translations, ORFs, motif hits, and a built-in restriction enzyme sidebar.

<p align="center">
  <a href="docs/images/sequence-workspace.png">
    <img src="docs/images/sequence-workspace.png" width="840" alt="OpenPlasmid Sequence workspace displaying a circular plasmid map alongside synchronized sequence tracks, translations, and restriction sidebar.">
  </a>
</p>

<a id="digest-and-pcr"></a>
<a id="alignment-and-gel"></a>
<a id="restriction-digest"></a>
<a id="gel"></a>

### 2. Restriction digestion & virtual gel electrophoresis

<table>
  <tr>
    <td width="50%" valign="top">
      <a href="docs/images/digest.png">
        <img src="docs/images/digest.png" width="100%" alt="Restriction digest dialog showing cut map, fragment end overhangs, inherited features, and expected gel bands.">
      </a>
      <p><strong>Restriction digestion</strong><br><sub>Plan single or multi-enzyme digests across 260 commercial enzymes and 395 aliases; inspect cut maps, 5′/3′/blunt ends, methylation sensitivity, inherited features, and predicted fragment bands (<a href="databases/enzymes/README.md#digest-evidence">enzyme guide</a>).</sub></p>
    </td>
    <td width="50%" valign="top">
      <a href="docs/images/gel.png">
        <img src="docs/images/gel.png" width="100%" alt="Virtual Gel workspace comparing restriction digest fragments and a PCR amplicon lane beside a DNA size ladder.">
      </a>
      <p><strong>Virtual gel sizing</strong><br><sub>Compare digest fragments, PCR products, and linearized vectors side-by-side against 12 built-in DNA size ladders, inspect individual bands, and rescale ranges dynamically (<a href="databases/ladders/README.md#supported-size-previews">ladder guide</a>).</sub></p>
    </td>
  </tr>
</table>

<a id="pcr"></a>
<a id="alignment"></a>

### 3. PCR primer design & sequence alignment

<table>
  <tr>
    <td width="50%" valign="top">
      <a href="docs/images/pcr.png">
        <img src="docs/images/pcr.png" width="100%" alt="PCR workspace displaying forward and reverse primers on the template sequence alongside amplicon size and primer quality metrics.">
      </a>
      <p><strong>PCR &amp; primer design</strong><br><sub>Design cloning or mutagenesis oligos automatically or highlight primers directly on the sequence; evaluate 5′ tails, melting temperatures, hairpins, dimers, and predicted amplicons live.</sub></p>
    </td>
    <td width="50%" valign="top">
      <a href="docs/images/alignment.png">
        <img src="docs/images/alignment.png" width="100%" alt="Pairwise alignment workspace highlighting base substitutions and amino-acid changes at original sequence coordinates.">
      </a>
      <p><strong>Pairwise &amp; multiple alignment</strong><br><sub>Compare DNA, RNA, or protein constructs in pairwise or multi-sequence alignments, review nucleotide and amino-acid differences at their source coordinates, and export aligned FASTA.</sub></p>
    </td>
  </tr>
</table>

<a id="assembly"></a>
<a id="history"></a>

### 4. Restriction–ligation, Gibson & Golden Gate cloning, and construct history

<table>
  <tr>
    <td width="50%" valign="top">
      <a href="docs/images/assembly.png">
        <img src="docs/images/assembly.png" width="100%" alt="Assembly workspace with circular schematic, sticky-end junction inspection, and live construct preview.">
      </a>
      <p><strong>Restriction–ligation assembly</strong><br><sub>Combine digested fragments on circular or linear schematics with automatic insert orientation, overhang compatibility verification, and live construct previews.</sub></p>
    </td>
    <td width="50%" valign="top">
      <a href="docs/images/history.png">
        <img src="docs/images/history.png" width="100%" alt="History genealogy diagram linking an assembled plasmid construct back through intermediate fragments to parental plasmids.">
      </a>
      <p><strong>Construct ancestry &amp; history</strong><br><sub>Trace assembled constructs back to parental vectors, amplicons, and restriction fragments with parent contribution bars and exportable cloning lineage diagrams.</sub></p>
    </td>
  </tr>
</table>

<a id="gibson"></a>
<a id="golden-gate"></a>

<table>
  <tr>
    <td width="58%" valign="top">
      <a href="docs/images/gibson-workspace.png">
        <img src="docs/images/gibson-workspace.png" width="100%" alt="Gibson / HiFi assembly workspace showing staged fragments, circular construct preview, and double-stranded overlap seam inspection.">
      </a>
      <p><strong>Gibson / HiFi assembly workbench</strong><br><sub>Stage PCR amplicons, digested backbones, synthetic dsDNA fragments, or bridging oligos; inspect overlap thermodynamics and double-stranded junction pairing, export oligo sheets, and calculate reaction mix volumes.</sub></p>
    </td>
    <td width="42%" valign="top">
      <a href="docs/images/gibson-reporter-map.svg">
        <img src="docs/images/gibson-reporter-map.svg" width="100%" alt="Exported circular Gibson construct map showing color-coded part arcs, annotated features, and assembly junctions.">
      </a>
      <p><strong>Part-colored assembly maps</strong><br><sub>Visualize how individual backbone and insert fragments join at every homology junction alongside inherited construct features.</sub></p>
    </td>
  </tr>
</table>

<a id="sequencing"></a>

### 5. Sequencing verification & chromatogram review

<table>
  <tr>
    <td width="58%" valign="top">
      <a href="docs/images/sequencing-workspace.png">
        <img src="docs/images/sequencing-workspace.png" width="100%" alt="Sequencing workspace displaying aligned ABI fluorescence traces, base quality bars, mapped read depth, and discrepancy navigation.">
      </a>
      <p><strong>Chromatogram &amp; FASTQ verification</strong><br><sub>Align Sanger traces to expected constructs, monitor mapped coverage depth, step through mismatches and low-quality base calls, or inspect FASTQ read quality and generate whole-plasmid consensus assemblies.</sub></p>
    </td>
    <td width="42%" valign="top">
      <a href="docs/images/sequencing-call-detail.png">
        <img src="docs/images/sequencing-call-detail.png" width="100%" alt="Close-up chromatogram view highlighting overlapping fluorescence dye peaks and a low-quality call bar at a discrepancy position.">
      </a>
      <p><strong>Base-level trace inspection</strong><br><sub>Examine overlapping fluorescence peaks and per-base quality scores side-by-side against the reference sequence to confirm mutations or mixed clones.</sub></p>
    </td>
  </tr>
</table>

---

<a id="experiment-pdf-reports"></a>

## Experiment PDF reports & publication figures

Generate formatted **US Letter experiment PDF reports** for lab notebooks and cloning records, or export standalone vector and raster graphics (`.svg`, `.png`, `.pdf`) for plasmid maps, sequence tracks, virtual gels, alignments, and construct history diagrams.

<p align="center">
  <a href="docs/reports/pUC19-digestion.pdf">
    <img src="docs/images/experiment-report-preview.png" width="840" alt="Multi-page experiment PDF report preview showing plasmid cleavage map, fragment overhang table, and predicted agarose gel.">
  </a>
</p>

<p align="center">
  <strong><a href="docs/reports/pUC19-digestion.pdf">Open sample Experiment Report (3-page PDF)</a></strong>
  &nbsp;·&nbsp;
  <a href="docs/images/experiment-report-preview.png">View full-resolution preview (PNG)</a>
</p>

<table>
  <tr>
    <td width="58%" valign="top">
      <p><strong>What experiment PDFs capture across workflows:</strong></p>
      <ul>
        <li><strong>Digestion</strong> — Substrate map with cut sites, enzyme recipe, cleavage overhangs, inherited annotations, and predicted gel.</li>
        <li><strong>PCR</strong> — Template and primer details, binding coordinates, product sizes, oligo metrics, and gel preview.</li>
        <li><strong>Assembly</strong> — Part orientations, junction overhang validation, source provenance, construct map, and verification gel.</li>
        <li><strong>Gibson</strong> — Part-colored construct map, junction &amp; reading-frame audit, oligo order tables, mix setup, and gel preview.</li>
        <li><strong>Golden Gate</strong> — Type IIS construct map, overhang fidelity &amp; internal-site audit, oligo order tables, cycling mix setup, and gel preview.</li>
        <li><strong>History</strong> — Multi-parent construct genealogy diagram, source snapshots, and recorded cloning lineage.</li>
      </ul>
    </td>
    <td width="42%" valign="top" align="center">
      <a href="docs/images/pUC19.svg">
        <img src="docs/images/pUC19.svg" width="100%" alt="Vector SVG circular plasmid map export with highlighted feature annotations.">
      </a>
      <p><strong>Publication-ready vector SVGs</strong><br><sub>Crisp vector exports (<a href="docs/images/pUC19.svg">sample <code>.svg</code></a>) ready for presentations, manuscripts, and illustration editors.</sub></p>
    </td>
  </tr>
</table>

---

<a id="download-and-install"></a>
<a id="install-and-launch"></a>

## Download and install

Official desktop installers for **macOS `14.4+` (Apple Silicon)** and **Windows `10 / 11` (`x64`)** are published free at **[openplasmid.org/download](https://openplasmid.org/download/)** and **[GitHub Releases](https://github.com/openplasmid/openplasmid/releases)**, with a native **Linux (`x86_64`)** executable coming soon. Everything required — runtime, sequence analysis tools, and built-in scientific catalogues — is included for offline use.

| Platform | Requirement | Installer |
| :--- | :--- | :--- |
| **Mac · Apple Silicon** | macOS `14.4+` (`arm64` M-series) | `OpenPlasmid-0.0.1-macOS-arm64.dmg` · [Mac guide](docs/installation/README.md#install-the-mac-app) |
| **Windows · 64-bit** | Windows `10` / `11` (`x64`) | `OpenPlasmid-0.0.1-Windows-x64-Setup.exe` · [Windows guide](docs/installation/README.md#install-the-windows-app) |
| **Linux · x86_64** | Ubuntu `22.04 / 24.04 LTS+` (`glibc 2.35+`) | *Coming soon* (`AppImage`) · [Run Python 3.12 engine today](docs/installation/README.md#install-from-a-checkout) |

> [!TIP]
> Check **Apple menu () → About This Mac**: **OpenPlasmid Desktop** requires **Chip: Apple M-series** (`arm64`); Intel (`x86_64`) Macs are not supported by compiled installers.

<a id="first-launch-and-troubleshooting"></a>
<a id="macos-blocks-openplasmid-on-first-launch"></a>

<details>
<summary><strong>First-launch Gatekeeper / SmartScreen approval, SHA-256 verification &amp; upgrades</strong></summary>

Early `0.0.1` installers ship unsigned while signing certificates are finalized. Verify the matching `-SHA256SUMS.txt` checksum first, then approve the one-time OS prompt:

- **macOS (`arm64`):**
  ```sh
  shasum -a 256 -c OpenPlasmid-0.0.1-macOS-arm64-SHA256SUMS.txt
  ```
  Drag **OpenPlasmid** to **Applications** and open it once; if blocked, click **Done** *(not Move to Trash)*, then open **System Settings → Privacy &amp; Security → Open Anyway**.
- **Windows (`x64`):**
  ```powershell
  Get-FileHash .\OpenPlasmid-0.0.1-Windows-x64-Setup.exe -Algorithm SHA256
  ```
  Compare against `OpenPlasmid-0.0.1-Windows-x64-Setup-SHA256SUMS.txt`, then click **More info → Run anyway** in SmartScreen.
- **Upgrading &amp; backups:** Quit OpenPlasmid and back up each project folder before upgrading. Local settings stay intact automatically. See the [Installation Guide](docs/installation/README.md).

</details>

---

<a id="supported-file-formats"></a>

## Supported formats & catalogues

| Format | Extensions | Support |
| :--- | :--- | :--- |
| **GenBank** | `.gb`, `.gbk` | Import and export annotated DNA with topology, feature locations, strands, qualifiers, and citations. |
| **FASTA** | `.fasta`, `.fa`, `.fas`, `.fna`, `.faa`, `.frn` | Import DNA, RNA, and protein sequences; export single or multiple-aligned records. |
| **Plain text** | `.txt` or clipboard paste | Import explicitly typed DNA, RNA, or protein sequences (with normalization preview); export letters. |
| **SnapGene `.dna`** | `.dna` | Import and export circular/linear DNA records, topology, annotated features, and primer binding sites; originals stay untouched. |
| **ABI chromatogram** | `.ab1`, `.abi` | Import or export base calls, fluorescence channels, orientation, and Phred quality scores. |
| **FASTQ** | `.fastq`, `.fq`, `.fastq.gz`, `.fq.gz` | Inspect read QC (JSON/Markdown reports) and run whole-plasmid consensus assembly + synthetic trace generation. |
| **Figures & Reports** | `.svg`, `.png`, `.pdf` | Standalone publication vector/raster figures and multi-page US Letter experiment PDFs. |
| **OpenPlasmid Projects** | Local project folder | Self-contained portable folders storing sequence revisions, captured originals, primer pairs, and construct lineage. |

- **Open Restriction Catalogue (`2026-12-05.2`):** **260** curated commercial enzymes + **395** active aliases built independently from open sources ([provenance &amp; limits](databases/enzymes/README.md)).
- **Offline Plasmid Feature Library:** **370** curated cloning landmarks compiled from permissive public-domain, CC0 1.0, and MIT sources ([feature library](databases/plasmid_features/README.md)).
- **Golden Gate Ligase Fidelity Catalogue:** Empirical Pryor et al. (2020) T4 DNA Ligase overhang matrices (`BsaI-HFv2`, `BsmBI-v2`, `BbsI-HF`, `SapI`, CC BY 4.0; [fidelity reference](databases/ligase_fidelity/README.md)).
- **12 Built-in DNA Ladders (`2026-11-17.1`):** 4 Penn State size standards plus 8 classic `pBR322`, `ΦX174`, `pUC19`, and `λ` digest markers ([ladder reference](databases/ladders/README.md#supported-size-previews)).
- **Bundled Examples:** [`pUC19.gb`](databases/plasmids/maps/pUC19.gb), `SB2CL GFP reporter`, `pBH4-His-SUMO-GFP-LPETGG`, `pBH4-MBP-TeCH`, linear phage `λ` (`J02459.1`), HIV-1 `HXB2`, and `pReporter_demo` ([examples index](databases/plasmids/README.md)).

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

<a id="frequently-asked-questions"></a>

## Frequently asked questions

<details>
<summary><strong>Is OpenPlasmid really free for both academia and industry?</strong></summary>

Yes — free for students, academic labs, teaching, non-profits, and commercial R&amp;D, with zero accounts, license keys, or seat limits. See [openplasmid.org/pledge](https://openplasmid.org/pledge/).

</details>

<a id="name-and-logo"></a>
<details>
<summary><strong>Can I reference OpenPlasmid or fork the open-source core, and how do I spot official builds?</strong></summary>

Anyone may freely use OpenPlasmid Desktop, refer to OpenPlasmid in papers, slides, teaching materials, and courses, link to `https://openplasmid.org`, and fork or modify the open-source scientific core under the **BSD 3-Clause License** ([LICENSE](LICENSE)) with no fees or royalties.

To protect scientists from impersonation, modified installers, and false association, third-party forks, derivative packages, redistributed builds, and unofficial websites must use a **different name and logo** and must not imply official endorsement, sponsorship, or affiliation with OpenPlasmid or [Luis Aguilera, PhD](https://openplasmid.org/developer/) (consistent with BSD 3-Clause condition 3 and the [Terms of Use](docs/installation/TERMS.md)). Official OpenPlasmid Desktop builds are published exclusively at [openplasmid.org/download/](https://openplasmid.org/download/) and [GitHub Releases](https://github.com/openplasmid/openplasmid/releases) with `-SHA256SUMS.txt` checksum verification.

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
<summary><strong>How do I report a bug, security issue, or request a feature?</strong></summary>

Open a ticket at [GitHub Issues](https://github.com/openplasmid/openplasmid/issues) or email [`service@openplasmid.org`](mailto:service@openplasmid.org) for bugs and feature requests. **Do not post security vulnerabilities or confidential sequences in public GitHub Issues** — please report vulnerabilities privately as described in [SECURITY.md](SECURITY.md).

</details>

---

<a id="developer"></a>

## Developer

**OpenPlasmid** is an independent open-core project created, designed, and maintained by **[Luis Aguilera, PhD](https://openplasmid.org/developer/)** in his free time to make fast, 100% local, and scientifically auditable molecular cloning software freely available to students, academic groups, and industry researchers.

<p>
  <a href="https://github.com/luisub"><img src="https://img.shields.io/badge/GitHub-%40luisub-0F172A?style=flat-square&logo=github" alt="Luis Aguilera on GitHub (@luisub)"></a>
  <a href="https://www.linkedin.com/in/luis-aguilera/"><img src="https://img.shields.io/badge/LinkedIn-Luis%20Aguilera-0F62FE?style=flat-square" alt="Luis Aguilera on LinkedIn"></a>
  <a href="https://openplasmid.org/developer/"><img src="https://img.shields.io/badge/Profile-openplasmid.org%2Fdeveloper-334155?style=flat-square" alt="Developer page on openplasmid.org"></a>
</p>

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

<p><sub>Created and maintained in his free time by <a href="https://openplasmid.org/developer/">Luis Aguilera, PhD</a> · <a href="https://github.com/luisub">GitHub (@luisub)</a> · <a href="https://www.linkedin.com/in/luis-aguilera/">LinkedIn</a> · <a href="mailto:service@openplasmid.org">service@openplasmid.org</a></sub></p>

</div>

<a id="license"></a>

## License

Copyright (c) 2026 Luis Aguilera. Repository source code is licensed under the **[BSD 3-Clause License](LICENSE)**. Compiled desktop installers are free to use under the [Terms of Use](docs/installation/TERMS.md) for research and educational use only (not clinical or diagnostic use; corroborate results with a second independent commercial tool). The **OpenPlasmid** name and logo identify official releases and repositories; third-party forks, derivative packages, and unofficial websites must use a different name and logo and must not imply official endorsement. Third-party libraries (**LGPLv3** Qt 6 / PySide6 / Shiboken6, **Apache-2.0** Kalign 4) and open datasets (**MIT**, **CC BY 4.0**, **CC0 1.0**) retain their own licenses ([Data Notices](docs/installation/DATA-NOTICES.md)). Provided **"AS IS"** without warranty.

[License](LICENSE) · [Terms of Use](docs/installation/TERMS.md) · [Privacy Notice](docs/installation/PRIVACY.md) · [Data Notices](docs/installation/DATA-NOTICES.md) · [Security Policy](SECURITY.md) · [Cite](CITATION.cff) · [DOI 10.5281/zenodo.25061266](https://doi.org/10.5281/zenodo.25061266)
