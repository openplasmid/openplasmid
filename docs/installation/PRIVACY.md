# OpenPlasmid Privacy Notice

**Effective Date:** 6 December 2026  
**Project:** OpenPlasmid  
**Contact:** `service@openplasmid.org` · `https://openplasmid.org/privacy/`

OpenPlasmid is free, open-core desktop software built so your scientific work stays entirely on your computer. This Privacy Notice explains the minimal technical behavior when you browse `openplasmid.org` or run compiled OpenPlasmid desktop releases with optional update checks.

## 1. Data OpenPlasmid Never Collects

OpenPlasmid **never** automatically uploads, reads, or transmits:
- DNA, RNA, or protein sequences, plasmid maps, annotations, primers, restriction digests, PCR runs, alignments, assemblies, or SQLite project files
- Application logs (`openplasmid.log`, stored strictly locally on your computer)
- User accounts, email addresses, license keys, device or hardware identifiers, MAC addresses, usernames, hostnames, analytics, behavioral tracking, or crash telemetry
- Website advertising, analytics, or cross-site tracking cookies, pixels, or browser tracking storage (`localStorage`, `sessionStorage`, or `indexedDB`)

## 2. Local Desktop Execution & Open-Source Scientific Core

OpenPlasmid Desktop is free-to-use ($0) software with an open-source **BSD 3-Clause** scientific core (`https://github.com/openplasmid/openplasmid`), governed by `LICENSE` and provided "AS IS" under `TERMS.md`. No account, registration, or license key is required to download, install, or run the application.

Local application preferences (including your first-launch license/terms acceptance `license_acknowledgment.json` and update check preference `preferences.json`) are saved strictly locally inside your OpenPlasmid application data directory:
- **macOS:** `~/Library/Application Support/openplasmid/`
- **Windows:** `%LOCALAPPDATA%\openplasmid\`
- **Linux:** `~/.local/share/openplasmid/`

You can inspect or delete those local files at any time.

## 3. Automatic Update Checks (`openplasmid.org`)

By default, compiled desktop releases perform a single lightweight HTTPS `GET` request on startup (and on demand via **Help → Check for updates…**) to read a static release manifest (`https://openplasmid.org/releases/latest.json`). This request sends only standard HTTP transport metadata (`User-Agent: OpenPlasmid-Desktop/<version>`). OpenPlasmid itself does not collect, log, or store visitor IP addresses or device identifiers; standard hosting infrastructure (Cloudflare Pages and GitHub Releases) transiently processes network transport metadata to deliver files and provides anonymous, aggregate download counts.

**Opt-out:** You can disable automatic startup update checks at any time by unchecking **Help → Check for updates automatically on startup** or setting environment variable `OPENPLASMID_DISABLE_UPDATE_CHECK=1`. With automatic update checks disabled, OpenPlasmid makes zero network requests and runs offline indefinitely.

**Website (`openplasmid.org`):** When you visit `openplasmid.org`, the page makes a single same-origin `GET` request to `/releases/downloads.json` to display the anonymous, aggregate release download count, and reads your browser's reported platform strictly client-side to pre-select the matching macOS, Windows, or Linux tab on download pages. No personal data is stored or transmitted.

## 4. Optional External Links

If you choose to click an optional external link or reference resource displayed in the application or documentation, your web browser opens that third party's website under that third party's own terms and privacy policy. OpenPlasmid never transmits your sequences, annotations, or project data to any third party without your explicit action.

## 5. Contact & Questions

For privacy or technical questions, contact `service@openplasmid.org` or open an issue at `https://github.com/openplasmid/openplasmid/issues`.
