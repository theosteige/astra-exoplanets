"""Clean auditable loader for the reviewed core submodules of vendor/spbin.

Loads only the audited pure-NumPy/SciPy modules (model, data, extinction, fit,
likelihood, spherex) directly from spbin211/vendor/spbin/src/spbin without
executing __init__.py or importing unreviewed routes (giant/subdwarf/wd/uv/etc.).
"""

from __future__ import annotations

import hashlib
import importlib.util
import sys
import types
from pathlib import Path

VENDOR_SPBIN_DIR = Path(__file__).resolve().parent / "vendor" / "spbin" / "src" / "spbin"
AUDITED_MODULES = ("model", "data", "extinction", "fit", "likelihood", "spherex")


def load_spbin():
    """Import and return audited spbin submodules as a namespace dict."""
    if "spbin.fit" not in sys.modules:
        pkg = types.ModuleType("spbin")
        pkg.__path__ = [str(VENDOR_SPBIN_DIR)]
        pkg.__package__ = "spbin"
        sys.modules["spbin"] = pkg
        for modname in AUDITED_MODULES:
            mod_path = VENDOR_SPBIN_DIR / f"{modname}.py"
            if not mod_path.exists():
                raise FileNotFoundError(f"Missing audited spbin module: {mod_path}")
            spec = importlib.util.spec_from_file_location(f"spbin.{modname}", mod_path)
            mod = importlib.util.module_from_spec(spec)
            sys.modules[f"spbin.{modname}"] = mod
            spec.loader.exec_module(mod)
    return {name: sys.modules[f"spbin.{name}"] for name in AUDITED_MODULES}


def sha256_file(path: Path | str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 16), b""):
            h.update(chunk)
    return h.hexdigest()
