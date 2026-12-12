# Install OpenPlasmid

[Mac desktop app](#install-the-mac-app) · [Windows desktop app](#install-the-windows-app) · [Linux desktop app](#linux-desktop-app) · [Python wheel](#install-a-wheel) · [Source checkout](#install-from-a-checkout)

## Install the Mac app

Official **OpenPlasmid Desktop** installers are free for students, academia, non-profits, and commercial R&D and ship as native disk images for **macOS 14.4+** on **Apple Silicon** (`OpenPlasmid-<version>-macOS-arm64.dmg`, M-series `arm64`; Intel `x86_64` Macs are not supported by compiled installers) from [openplasmid.org/download](https://openplasmid.org/download/) and [GitHub Releases](https://github.com/openplasmid/openplasmid/releases). Each Mac app bundles Python, dynamically linked LGPLv3 Qt libraries, `kalign-python` (`Apache-2.0`), and built-in scientific catalogues. Early builds may ship ad-hoc signed before Apple Developer notarization is enabled; see the [macOS first-launch steps](../../README.md#macos-blocks-openplasmid-on-first-launch) if Gatekeeper prompts on first open.

1. Verify the downloaded disk image against its release `SHA256SUMS.txt` (`shasum -a 256 -c OpenPlasmid-<version>-macOS-arm64-SHA256SUMS.txt`).
2. Before upgrading from an earlier release, quit OpenPlasmid and back up each entire project folder: newer analysis engines upgrade project schemas and earlier versions may not reopen them.
3. Open the DMG, drag **OpenPlasmid** into **Applications**, choose **Replace** if asked, eject the image, and open **Applications → OpenPlasmid**.
4. On first launch, review and accept the license, Terms of Use ("AS IS"), and Privacy Notice in the one-time welcome dialog (no account or license key required; adjust update-check preferences or view notices later via **Help → Check for updates automatically on startup** and **Help → About OpenPlasmid & Legal Notices…**). Upgrading OpenPlasmid later preserves your local acceptance and preferences in `~/Library/Application Support/openplasmid/` automatically. [Licensing, terms & privacy](../licensing.md) · [Terms of Use](TERMS.md) · [Privacy Notice](PRIVACY.md)

## Install the Windows app

The Windows x64 installer (`OpenPlasmid-<version>-Windows-x64-Setup.exe`, Windows 10/11 x64) ships compiled desktop application and alignment worker binaries together with bundled Apache-2.0 `kalign.exe` and dynamically linked LGPLv3 Qt DLLs from [openplasmid.org/download](https://openplasmid.org/download/) and [GitHub Releases](https://github.com/openplasmid/openplasmid/releases). [Licensing & offline use](../licensing.md)

1. Verify the installer digest against `SHA256SUMS.txt` (`Get-FileHash OpenPlasmid-<version>-Windows-x64-Setup.exe -Algorithm SHA256`).
2. Back up any existing project folders before upgrading, run the Setup installer (for early unsigned builds prior to Windows Authenticode signing, click **More info → Run anyway** in Windows SmartScreen), and launch **OpenPlasmid**.
3. Review and accept the license, Terms of Use ("AS IS"), and Privacy Notice on first launch (no account or license key required; adjust update-check preferences and legal notices later via the **Help** menu). Upgrading OpenPlasmid preserves your local acceptance and preferences in `%LOCALAPPDATA%\openplasmid\` automatically. [Licensing, terms & privacy](../licensing.md) · [Terms of Use](TERMS.md) · [Privacy Notice](PRIVACY.md)

<a id="linux-desktop-app"></a>

## Linux desktop app (coming soon)

A compiled **Linux (`x86_64`)** desktop executable (`AppImage` targeting **Ubuntu `22.04 / 24.04 LTS+`**, `glibc 2.35+`, 64-bit X11 and Wayland) is coming soon. Linux users who want to run OpenPlasmid's scientific engine right now can install from a [Python wheel](#install-a-wheel) or [source checkout](#install-from-a-checkout) below.

<a id="install-a-wheel"></a>

## Install a Python wheel (Python 3.12+)

The Python package in this repository provides the headless scientific engine (`openplasmid.domain`, `operations`, `rendering`, `io`, `storage`, and `application`) and built-in open catalogues with zero Qt dependencies. `docs/installation/runtime-requirements.txt` guards `kalign-python` with `sys_platform != "win32"` and includes `tzdata` on Windows. [Runtime requirements](runtime-requirements.txt)

To qualify or run a locally built wheel in an isolated environment:

```sh
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install dist/openplasmid-*.whl
python -m pip check
python -c "import openplasmid, openplasmid.operations.restriction as r; print(openplasmid.__version__)"
```

## Install from a checkout

Open a terminal in the root of this repository, alongside `pyproject.toml`. [Project backup and exchange](../importing_sequences.md#save-and-reopen-a-project)

### Install with Python 3.12

```sh
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r docs/installation/requirements.txt
python -m pip check
python -m databases.enzymes.build_catalogue --output databases/enzymes/restriction_enzymes.sqlite3
python -c "import openplasmid; print('OpenPlasmid', openplasmid.__version__, 'ready')"
```

### Install with Conda

From the repository root, create and activate the named environment:

```sh
conda env create -f docs/installation/environment.yml
conda activate openplasmid
python -m pip check
python -m databases.enzymes.build_catalogue --output databases/enzymes/restriction_enzymes.sqlite3
```

Both installation methods install the scientific engine dependencies (no Qt installation required). [Runtime requirements](runtime-requirements.txt) · [Checkout requirements](requirements.txt) · [Conda environment](environment.yml)

### Build a wheel from source

From the root of this repository or an unpacked source archive, run `python -m pip install build`, then `python -m build --wheel`. The build writes the wheel to `dist/`. [Build configuration](../../pyproject.toml)

## Reference data

The examples, feature catalogue, 370-part plasmid feature library, Golden Gate ligase fidelity catalogue, ladder catalogue, and distributable GenBank maps come with this repository. To run restriction digests in a source checkout, build the local SQLite enzyme catalogue offline from `databases/enzymes/references.json` and `databases/enzymes/TESELAGEN-LICENSE.txt` (independent of NEB REBASE and Biopython's `Restriction_Dictionary`):

```sh
python -m databases.enzymes.build_catalogue --output databases/enzymes/restriction_enzymes.sqlite3
```

The enzyme guide documents offline rebuilds, corroboration, and SHA-256 verification. [Enzyme setup and provenance](../../databases/enzymes/README.md#rebuild-and-verify) · [Reference data index](../../databases/README.md)
