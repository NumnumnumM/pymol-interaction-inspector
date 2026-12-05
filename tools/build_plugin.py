#!/usr/bin/env python3
"""Build the PyMOL plugin ZIP from repository sources, using only the stdlib."""

import argparse
import ast
import hashlib
import os
from pathlib import Path
import re
import tempfile
import zipfile


ROOT = Path(__file__).resolve().parents[1]
PACKAGE = ROOT / "interaction_inspector"
LICENSE = ROOT / "LICENSE"


def read_version():
    """Read a literal __version__ without importing PyMOL or plugin code."""
    tree = ast.parse((PACKAGE / "__init__.py").read_text(encoding="utf-8"))
    for node in tree.body:
        if isinstance(node, ast.Assign) and any(
            isinstance(target, ast.Name) and target.id == "__version__"
            for target in node.targets
        ):
            version = ast.literal_eval(node.value)
            if isinstance(version, str) and re.fullmatch(r"\d+\.\d+\.\d+(?:[a-zA-Z0-9.+-]*)", version):
                return version
            raise ValueError("__version__ must be a safe version string")
    raise ValueError("No literal __version__ found in interaction_inspector/__init__.py")


def build(output_dir):
    version = read_version()
    modules = sorted(PACKAGE.glob("*.py"))
    locales_dir = PACKAGE / "locales"
    locale_files = sorted(locales_dir.glob("*.json")) if locales_dir.is_dir() else []
    if not modules or not (PACKAGE / "__init__.py").is_file():
        raise ValueError("Plugin package is missing")
    if not LICENSE.is_file() or not LICENSE.read_bytes().strip():
        raise ValueError("LICENSE is missing or empty; include the license with the plugin")
    output_dir = Path(output_dir).expanduser().resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    target = output_dir / ("interaction_inspector-" + version + ".zip")
    descriptor, temporary = tempfile.mkstemp(prefix=".interaction-inspector-", suffix=".tmp", dir=output_dir)
    os.close(descriptor)
    try:
        with zipfile.ZipFile(temporary, "w", compression=zipfile.ZIP_DEFLATED) as archive:
            for module in modules:
                archive.write(module, arcname="interaction_inspector/" + module.name)
            for locale in locale_files:
                archive.write(locale, arcname="interaction_inspector/locales/" + locale.name)
            archive.write(LICENSE, arcname="interaction_inspector/LICENSE")
        os.replace(temporary, target)
    finally:
        if os.path.exists(temporary):
            os.unlink(temporary)
    digest = hashlib.sha256(target.read_bytes()).hexdigest()
    extra = " + {} locale(s)".format(len(locale_files)) if locale_files else ""
    print("Built {} ({} modules{})".format(target, len(modules), extra))
    print("SHA-256: " + digest)
    return target


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=ROOT / "dist", help="ZIP destination (default: repository dist/)")
    arguments = parser.parse_args()
    build(arguments.output_dir)


if __name__ == "__main__":
    main()
