#!/usr/bin/env python3
"""Install or sync Interaction Inspector directly into the local PyMOL user plugin directory.

Uses only the Python standard library and matches PyMOL's own
`pymol.plugins.installation.get_default_user_plugin_path()` resolution:
  - Windows: %APPDATA%\\pymol\\startup\\interaction_inspector
  - Linux / macOS: ~/.pymol/startup/interaction_inspector
"""

import argparse
import hashlib
import os
from pathlib import Path
import shutil
import sys

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from build_plugin import LICENSE, PACKAGE, read_version


def default_startup_dir():
    """Return PyMOL's default per-user startup plugin directory."""
    appdata = os.environ.get("APPDATA")
    if os.name == "nt" and appdata:
        return Path(appdata) / "pymol" / "startup"
    return Path.home() / ".pymol" / "startup"


def _package_manifest():
    """Return {relative_posix_path: source_Path} matching tools/build_plugin.py."""
    modules = sorted(PACKAGE.glob("*.py"))
    locales_dir = PACKAGE / "locales"
    locale_files = sorted(locales_dir.glob("*.json")) if locales_dir.is_dir() else []
    if not modules or not (PACKAGE / "__init__.py").is_file():
        raise ValueError("Plugin package is missing: " + str(PACKAGE))
    if not LICENSE.is_file() or not LICENSE.read_bytes().strip():
        raise ValueError("LICENSE is missing or empty")
    manifest = {}
    for module in modules:
        manifest[module.name] = module
    for locale in locale_files:
        manifest["locales/" + locale.name] = locale
    manifest["LICENSE"] = LICENSE
    return manifest, len(modules), len(locale_files)


def _sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _remove_pycache(root):
    removed = 0
    if not root.exists():
        return 0
    for cache_dir in list(root.rglob("__pycache__")):
        if cache_dir.is_dir():
            shutil.rmtree(cache_dir, ignore_errors=True)
            removed += 1
    for pyc in list(root.rglob("*.pyc")):
        try:
            pyc.unlink()
            removed += 1
        except OSError:
            pass
    return removed


def install(startup_dir=None, *, quiet=False):
    version = read_version()
    manifest, n_modules, n_locales = _package_manifest()
    target_root = (Path(startup_dir).expanduser().resolve()
                   if startup_dir else default_startup_dir().resolve()) / "interaction_inspector"
    target_root.mkdir(parents=True, exist_ok=True)

    updated = 0
    unchanged = 0
    for rel, src in manifest.items():
        dst = target_root / rel
        dst.parent.mkdir(parents=True, exist_ok=True)
        src_bytes = src.read_bytes()
        if dst.is_file() and dst.read_bytes() == src_bytes:
            unchanged += 1
            continue
        dst.write_bytes(src_bytes)
        updated += 1

    # Remove obsolete files that are no longer part of the package manifest
    expected_rel = {Path(rel).as_posix() for rel in manifest}
    removed = 0
    for existing in sorted(target_root.rglob("*"), reverse=True):
        if existing.is_dir():
            if existing.name == "__pycache__":
                shutil.rmtree(existing, ignore_errors=True)
            elif existing != target_root and not any(existing.iterdir()):
                try:
                    existing.rmdir()
                except OSError:
                    pass
            continue
        rel = existing.relative_to(target_root).as_posix()
        if rel.startswith("__pycache__/") or "/__pycache__/" in rel or existing.suffix == ".pyc":
            try:
                existing.unlink()
            except OSError:
                pass
            continue
        if rel not in expected_rel:
            existing.unlink()
            removed += 1

    # Clear bytecode caches whenever any file changed so PyMOL never loads stale .pyc
    if updated or removed:
        _remove_pycache(target_root)

    # Verify byte-for-byte integrity of every installed file
    for rel, src in manifest.items():
        dst = target_root / rel
        if not dst.is_file() or _sha256(dst) != _sha256(src):
            raise RuntimeError(f"Install integrity check failed for {rel}")

    if not quiet:
        print(
            f"Installed Interaction Inspector v{version} -> {target_root}\n"
            f"  Files: {n_modules} modules + {n_locales} locale(s) + LICENSE "
            f"(updated={updated}, unchanged={unchanged}, removed={removed})"
        )
    return target_root


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--target",
        type=Path,
        default=None,
        help="Override PyMOL startup plugin directory (default: PyMOL user startup dir)",
    )
    parser.add_argument("--quiet", action="store_true", help="Suppress stdout summary")
    args = parser.parse_args()
    install(args.target, quiet=args.quiet)


if __name__ == "__main__":
    main()
