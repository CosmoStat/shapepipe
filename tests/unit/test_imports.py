"""Import every package submodule."""

import importlib
import pkgutil
import subprocess
import sys

import pytest
import shapepipe


def _submodules():

    return sorted(
        module_info.name
        for module_info in pkgutil.walk_packages(
            shapepipe.__path__,
            prefix=f"{shapepipe.__name__}.",
        )
    )


@pytest.mark.parametrize("module_name", _submodules())
def test_submodule_imports(module_name):

    try:
        importlib.import_module(module_name)
    except ModuleNotFoundError as err:
        if err.name == "fitsio":
            pytest.skip(
                "fitsio ships in the image (the `fitsio` extra), not the "
                "`test` extra"
            )
        raise


def test_runners_import_without_loading_jax():
    """A run that uses no JAX engine never pays for importing it: every
    runner loads JAX only when its engine is asked for."""
    runners = [m for m in _submodules() if m.endswith("_runner")]
    code = "import importlib, sys\n" + "".join(
        f"importlib.import_module({m!r})\n" for m in runners
    ) + "assert 'jax' not in sys.modules"
    subprocess.run([sys.executable, "-c", code], check=True)
