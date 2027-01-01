"""PERSISTENT MULTI-MODULE GPU SERVER PACKAGE.

The pixel-level chromatic PSF model lives in the external :mod:`tael` package.
This package retains only :mod:`~shapepipe.modules.jax_psf_package.gpu_server`,
ShapePipe's persistent Unix-socket GPU daemon shared by PSF fitting, Tractor
photometry, and ``frostz`` photo-z.
"""
