# Workspace Rules — Interaction Inspector

## Local PyMOL Auto-Install (Required After Every Code Change)
- Whenever any file under `interaction_inspector/` (including `locales/*.json`) or `LICENSE` is added, edited, or removed, **always run** `python tools/install_local_pymol.py` before finishing your task so the user's local PyMOL plugin installation (`%APPDATA%\pymol\startup\interaction_inspector` on Windows, `~/.pymol/startup/interaction_inspector` on Linux/macOS) stays automatically synced.
- Verify the command exits with code `0` and note in your reply that the local PyMOL plugin has been updated (reminding the user to restart PyMOL if it was already open).

## Core Engineering Invariants
- **Zero external hard dependencies**: standard library + host PyMOL / Qt (PyQt5 & PyQt6) only; any NumPy acceleration must remain strictly optional with exact stdlib fallback.
- **Line endings**: keep `.py`, `.json`, `.md`, and `.yml` files LF-only (`\n`).
- **Verification**:
  - Pure stdlib suite: `python -B -m unittest discover -s tests -p "test_*.py"`
  - Local PyMOL offscreen suite (Windows): `$env:QT_QPA_PLATFORM='offscreen'; $env:II_DISABLE_SETTINGS_PERSISTENCE='1'; C:\ProgramData\pymol\python.exe -B -m unittest discover -s tests -p "test_*.py"`
