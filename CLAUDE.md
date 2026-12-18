# Chromatin Studio

The rules for working in this repository are in AGENTS.md, imported here so that Claude Code loads them automatically:

@AGENTS.md

## Paths
Paths come from `local_paths.yaml` (gitignored, repository root; template `local_paths.example.yaml`), loaded by `chromatin_studio/local_paths.py`. To relocate Dropbox folders, edit that file and run `python tools/paths.py --check`. Never hard-code a machine path.
