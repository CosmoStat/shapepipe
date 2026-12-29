"""FAKE INTERP RUNNER.

Module runner for ``fake_psf`` under the ``<psf>_interp_runner`` name.

The Snakemake workflow's configs read the galaxy PSF from
``${SP_PSF_RUNNER}`` (``fake_interp_runner`` for ``psf_model: fake``,
``psfex_interp_runner`` for ``psf_model: fitted``). It writes the same
``galaxy_psf`` SqliteDict, taken from the simulation's PSF dictionary instead
of a fitted model. Bash job scripts use the equivalent ``fake_psf_runner``.

:Author: Martin Kilbinger <martin.kilbinger@cea.fr>

"""

from shapepipe.modules.fake_psf_package import fake_psf
from shapepipe.modules.module_decorator import module_runner


@module_runner(
    version="1.0",
    file_pattern=["sexcat"],
    file_ext=".fits",
    depends=["numpy", "astropy", "sqlitedict"],
    numbering_scheme="-000-000",
)
def fake_interp_runner(
    input_file_list,
    run_dirs,
    file_number_string,
    config,
    module_config_sec,
    w_log,
):
    """Define The Fake Interp Runner."""
    sexcat_path = input_file_list[0]
    psf_dict_path = config.getexpanded(module_config_sec, "PSF_DICT_PATH")
    save_stamps = config.getexpandedboolean(
        module_config_sec, "SAVE_STAMPS", fallback=True
    )
    output_path = f'{run_dirs["output"]}/galaxy_psf{file_number_string}.sqlite'

    inst = fake_psf.FakePsf(
        sexcat_path,
        psf_dict_path,
        output_path,
        w_log,
        save_stamps=save_stamps,
    )
    inst.process()

    return None, None
