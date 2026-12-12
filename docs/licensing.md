# OpenPlasmid Licensing, Terms of Use, Updates & Privacy

- **Python scientific engine & open catalogues (this repository):** Open-source software licensed under the **[BSD 3-Clause License](../LICENSE)**.
- **OpenPlasmid Desktop installers (macOS `arm64` and Windows `x64`; Linux `x86_64` coming soon):** Free for students, academic groups, non-profits, and commercial R&D under the [Terms of Use](installation/TERMS.md) — no account, registration, or license key required.

All software and reference catalogues are provided **"AS IS"** without warranty under the [Terms of Use](installation/TERMS.md).

## First-Time Download & Launch

1. Download an official macOS `.dmg` or Windows `Setup.exe` installer from [openplasmid.org/download](https://openplasmid.org/download/) or [GitHub Releases](https://github.com/openplasmid/openplasmid/releases).
2. Install and launch OpenPlasmid on your Mac or Windows computer.
3. On first launch in packaged installers, review the welcome dialog ([Terms of Use](installation/TERMS.md), [Privacy Notice](installation/PRIVACY.md), and [Data Notices](installation/DATA-NOTICES.md)), confirm acceptance, and click **Continue to OpenPlasmid**.
4. Your acceptance (`license_acknowledgment.json`) is saved strictly locally on your computer:
   - **macOS:** `~/Library/Application Support/openplasmid/`
   - **Windows:** `%LOCALAPPDATA%\openplasmid\`
   - **Linux:** `~/.local/share/openplasmid/`

You may install and run official OpenPlasmid Desktop binaries on unlimited computers for research, teaching, or commercial R&D at zero cost, and you may inspect, modify, and redistribute the Python scientific library in this repository under the BSD 3-Clause License.

## Working Offline Forever (Labs & Travel)

Once installed, OpenPlasmid runs **completely offline indefinitely** with no periodic online check-ins or clock checks. All sequence files, annotations, digests, PCR runs, alignments, assemblies, and SQLite project files stay strictly on your computer.

## Software Updates & Privacy Controls

- **Automatic update checks (opt-out available):** By default, compiled desktop releases perform a single lightweight HTTPS `GET` request on startup (and on demand via **Help → Check for updates…**) to read `https://openplasmid.org/releases/latest.json` and show a non-blocking **Download Update…** banner when a newer release is available. Clicking **Download Update…** opens `https://openplasmid.org/updates`.
- **Full offline opt-out:** Disable automatic startup update checks at any time by unchecking **Help → Check for updates automatically on startup** or setting `OPENPLASMID_DISABLE_UPDATE_CHECK=1`. With update checks disabled, OpenPlasmid makes zero network requests.
- **Seamless upgrades:** Installing a newer macOS `.dmg` or Windows `Setup.exe` preserves your local projects, update preferences, and local terms acceptance automatically.
- **Zero telemetry:** OpenPlasmid collects **zero** accounts, emails, device identifiers, analytics, crash telemetry, sequences, annotations, projects, or remote logs. Read [PRIVACY.md](installation/PRIVACY.md) (`Effective Date: 6 December 2026`) for full details.

## Project Name, Logo & Official Distribution

Anyone may freely use OpenPlasmid Desktop, refer to or cite OpenPlasmid in papers, slides, teaching materials, and courses, link to `https://openplasmid.org`, and fork or modify the open-source scientific core under the **BSD 3-Clause License** with zero fees or royalties.

To protect researchers from impersonation, modified installers, and false association:

- Third-party forks, derivative packages, redistributed builds, and unofficial websites must use a **different name and logo** and must not imply official endorsement, sponsorship, or affiliation with OpenPlasmid or Luis Aguilera, PhD (consistent with BSD 3-Clause condition 3).
- Official OpenPlasmid Desktop installers are published exclusively at [openplasmid.org/download/](https://openplasmid.org/download/) and [GitHub Releases](https://github.com/openplasmid/openplasmid/releases) with `-SHA256SUMS.txt` checksum verification.

## Third-Party Software & Data Notices

Dynamically linked Qt 6 / PySide6 / Shiboken6 libraries in compiled desktop builds are distributed under **LGPLv3**, Kalign 4 (`kalign-python` / `kalign.exe`) is distributed under **Apache-2.0**, and the open scientific catalogues (`2026-12-05.2` restriction enzymes, 370-part plasmid feature library, Pryor et al. (2020) Golden Gate ligase fidelity matrices, DNA ladders, feature fingerprints, and example plasmids) retain their respective **MIT**, **CC BY 4.0**, and **CC0 1.0** attributions as documented in [DATA-NOTICES.md](installation/DATA-NOTICES.md).
