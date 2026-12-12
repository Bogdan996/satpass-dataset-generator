# Security Policy

## Reporting a Vulnerability

Please do **not** open a public issue for security problems. Use GitHub's
private vulnerability reporting:

https://github.com/Bogdan996/satpass-dataset-generator/security/advisories/new

## Handling of Secrets

- This repository contains no credentials. Local `.env` files (e.g. GitHub
  tokens used for pushing) are gitignored and must never be committed.
- If a token is ever exposed, revoke it immediately at
  https://github.com/settings/tokens and issue a replacement.
- TLE files and generated parquet datasets are public orbital data; they are
  not considered sensitive.

## Supported Versions

Only the latest release on `main` is maintained. Prebuilt `ckernels.dll`
binaries are published with tagged releases; please rebuild from source if
you need a DLL for a platform other than Windows x64.
