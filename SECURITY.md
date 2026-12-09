# Security Policy

## Supported Versions

| Version | Supported |
| :--- | :--- |
| `0.0.1` (latest `main`) | Yes |

## Reporting a Vulnerability

**Please do not report security vulnerabilities through public GitHub Issues.**

If you discover a security issue in the OpenPlasmid Python scientific core (such as file parsing, SVG rendering, SQLite project handling, or dependency vulnerabilities) or in the compiled OpenPlasmid Desktop installers:

1. **GitHub Private Vulnerability Reporting (preferred):** Use **Security → Advisories → Report a vulnerability** on `https://github.com/openplasmid/openplasmid`.
2. **Email fallback:** Send a detailed report to [`service@openplasmid.org`](mailto:service@openplasmid.org) with the subject `[Security] OpenPlasmid`. Please avoid attaching confidential biological sequences if not needed to reproduce the issue.

Include the affected component/version, reproduction steps or a minimal proof-of-concept input, and expected vs. observed behavior. We aim to acknowledge reports within 3 business days and coordinate a fix before public disclosure.

## Official Releases & Reporting Impersonation

Official OpenPlasmid Desktop installers are published exclusively at `https://openplasmid.org/download/` and `https://github.com/openplasmid/openplasmid/releases` (with matching `-SHA256SUMS.txt` checksums). Third-party forks, derivative packages, and unofficial websites must use a different name and logo and must not imply official endorsement.

If you encounter suspected spoofed installers, lookalike packages, or impersonation websites using the OpenPlasmid name or logo, report them to [`service@openplasmid.org`](mailto:service@openplasmid.org) with the subject `[Impersonation] OpenPlasmid`.
