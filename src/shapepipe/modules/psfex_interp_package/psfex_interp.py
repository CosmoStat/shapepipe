"""PSFEX INTERP SCRIPT.

Re-exports the PSF evaluation core from :mod:`tael.evaluate` and keeps
ShapePipe's UNIONS catalogue I/O, SED loader (:func:`load_tile_sed`), and
:class:`PSFExInterpolator` runner here.
"""

import logging
import multiprocessing as mp
import os
import re
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from tael import evaluate as _eval

from shapepipe.modules.psfex_reg_package.psfex_reg import _ccd_id_from_path
from shapepipe.modules.psfex_reg_package.star_field import on_ccd_grid
from shapepipe.modules.psfex_reg_package.star_fit import STAR_SKY_HDU
from shapepipe.pipeline import file_io
from shapepipe.utilities import threads

try:
    import galsim
    import_fail = False
except ImportError:
    import_fail = True

globals().update({k: v for k, v in vars(_eval).items() if not k.startswith("__")})

def load_tile_sed(
    data, tile, frostz_sed, w_log, *, chromatic=False, dust_map=None
):
    """The observed colour of every tile object, for a PSF model with a colour term.

    Objects with a valid frostz colour keep their own ``B_LN``, ``V_DCR`` and
    ``B_LN_HSC_G`` (dereddened, above the Milky Way); objects without one (and every object on
    a chromatic run without a ``frostz_sed`` file) take the five-band
    shear-sample mean at their dereddened r-band magnitude (``MAG_AUTO - A_r``).
    When ``dust_map`` is given, the chosen intrinsic moments are reddened by
    the line-of-sight Milky Way ``E(B-V)`` so the PSF is evaluated at the
    observed spectrum arriving at the telescope.

    Parameters
    ----------
    data : numpy.ndarray
        The tile catalogue's rows.
    tile : str
        Tile number.
    frostz_sed : str or None
        The tile's ``frostz_sed`` file; empty when photo-z did not run or the
        PSF model has no colour term.
    w_log : logging.Logger
    chromatic : bool, optional
        When ``True`` and ``frostz_sed`` is empty, return the r-magnitude
        fallback colours for every object instead of ``None``.
    dust_map : str or Path or None, optional
        HEALPix SFD ``E(B-V)`` FITS map. Empty or ``None`` (as on simulated
        tiles) applies no Galactic reddening.

    Returns
    -------
    dict of numpy.ndarray or None
        ``b_ln``, ``v_dcr_45``, ``b_ln_hsc_g``, ``b_ln_hsc_z``, ``valid`` (and ``ebv`` when ``dust_map`` is
        given) per row; ``None`` for a PSF model without a colour term.
    """
    if not frostz_sed and not chromatic:
        return None
    from shapepipe.modules.jax_psf_package.colour_term import (
        galaxy_fallback_spectral_moments,
        redden_moments,
    )

    names = data if isinstance(data, dict) else data.dtype.names
    mag_r = data["MAG_AUTO"] if (names is not None and "MAG_AUTO" in names) else None
    n_obj = len(data["NUMBER"]) if isinstance(data, dict) else len(data)

    ebv = None
    if dust_map:
        from shapepipe.modules.tractor_package.tile import lookup_ebv

        if n_obj == 0:
            ebv = np.zeros(0, dtype=np.float64)
        elif names is not None and "XWIN_WORLD" in names and "YWIN_WORLD" in names:
            ebv = np.asarray(
                lookup_ebv(data["XWIN_WORLD"], data["YWIN_WORLD"], dust_map),
                dtype=np.float64,
            )
            ebv = np.where(np.isfinite(ebv), ebv, 0.0)
        else:
            raise KeyError(
                f"Tile catalogue for {tile} lacks XWIN_WORLD/YWIN_WORLD "
                "required to look up Galactic E(B-V)"
            )

    mag_r_fb = mag_r
    if mag_r is not None and ebv is not None:
        from shapepipe.modules.tractor_package.constants import EXT_COEFF

        mr = np.asarray(mag_r, dtype=np.float64)
        ok_m = np.isfinite(mr) & (mr > 0.0) & (mr < 50.0)
        mag_r_fb = np.where(ok_m, mr - EXT_COEFF["r"] * ebv, mr)

    moments = galaxy_fallback_spectral_moments(mag_r_fb, n=n_obj)
    n_own = 0
    if frostz_sed:
        from shapepipe.modules.frostz_package import load_frostz_sed

        sed = load_frostz_sed(frostz_sed, data, tile)
        own = (
            np.asarray(sed["valid"], dtype=bool)
            & np.isfinite(sed["b_ln"])
            & np.isfinite(sed["v_dcr_45"])
        )
        n_own = int(own.sum())
        moments = {
            name: np.where(own & np.isfinite(sed[name]), sed[name], mean)
            for name, mean in moments.items()
        }

    if ebv is not None:
        moments = redden_moments(moments, ebv)

    dust_note = (
        f", mean E(B-V)={float(np.mean(ebv)):.4f}"
        if (ebv is not None and n_obj > 0)
        else ""
    )
    if not frostz_sed:
        w_log.info(
            f"chromatic PSF fallback colour for tile {tile}: "
            f"0/{n_obj} own, {n_obj} from r-magnitude table{dust_note}"
        )
    else:
        w_log.info(
            f"frostz chromatic SED for tile {tile}: "
            f"own={n_own}/{n_obj}, fallback={n_obj - n_own}{dust_note}"
        )

    out = dict(moments, valid=np.ones(n_obj, dtype=bool))
    if ebv is not None:
        out["ebv"] = ebv
    return out



class PSFExInterpolator(object):
    """The PSFEx Interpolator Class.

    This class uses a PSFEx output file to compute the PSF at desired
    positions.

    Parameters
    ----------
    dotpsf_path : str
        Path to PSFEx output file; can be `None` in multi-epoch mode
    galcat_path : str
        Path to SExtractor-like galaxy catalogue
    output_path : str
        Path to folder where output PSFs should be written
    img_number : str
        File number string
    w_log : logging.Logger
        Logging instance
    pos_params : list, optional
        Desired position parameters, ff provided, there should be exactly two,
        and they must also be present in the galaxy catalogue; otherwise,
        they are read directly from the ``.psf`` file.
    get_shapes : bool
        If ``True`` will compute shapes for the PSF model
    star_thresh : int
        Threshold of stars under which the PSF is not interpolated
    thresh_chi2 : int
        Threshold for chi squared
    stamp_phase : bool
        If ``True``, render each PSF at the sub-pixel phase of the stamp it is
        compared with or fitted against, rather than centred; see
        :meth:`_stamp_offsets` and :meth:`process_me`
    reserve_gate : dict, optional
        Thresholds of the reserve-star gate, the ``max_dg`` and ``max_dT``
        arguments of :func:`reserve_gate_passes`, applied by the
        validation pass; ``None`` measures the reserve stars without judging
        the model. See :meth:`_judge_reserve`.
    frostz_sed : str, optional
        The tile's ``frostz_sed`` file. Its ``B_LN`` and ``V_DCR`` set the
        colour at which each galaxy's PSF is evaluated, for a model with a
        colour term.
    galaxies_held_out : bool, optional
        If ``True``, galaxies receive the model fitted without the held-out
        stars; the validation pass then records that model as theirs.

    """

    def __init__(
        self,
        dotpsf_path,
        galcat_path,
        output_path,
        img_number,
        w_log,
        pos_params=None,
        get_shapes=True,
        star_thresh=20,
        chi2_thresh=2,
        stamp_phase=True,
        reserve_gate=None,
        frostz_sed=None,
        gaia_cat=None,
        galaxies_held_out=False,
        chromatic_psf=False,
        dust_map=None,
        save_stamps=True,
    ):

        # Path to PSFEx output file
        self._dotpsf_path = dotpsf_path
        if not isinstance(dotpsf_path, type(None)) and not os.path.isfile(
            dotpsf_path
        ):
            raise ValueError(f"Cound not find file {dotpsf_path}.")

        # Path to catalogue containing galaxy positions
        if os.path.isfile(galcat_path):
            self._galcat_path = galcat_path
        else:
            raise ValueError(f"Cound not find file {galcat_path}.")

        # Path to output file to be written
        self._output_path = output_path + "/galaxy_psf"
        # Path to output file to be written for validation
        self._output_path_validation = output_path + "/validation_psf"
        # if required, compute and save shapes
        self._compute_shape = get_shapes
        # Number of stars under which we don't interpolate the PSF
        self._star_thresh = star_thresh

        self._chi2_thresh = chi2_thresh

        self._stamp_phase = stamp_phase
        self._reserve_gate = reserve_gate
        self._frostz_sed = frostz_sed or None
        self._gaia_cat = gaia_cat or None
        self._galaxies_held_out = galaxies_held_out
        self._chromatic_psf = bool(chromatic_psf)
        self._dust_map = dust_map or None
        self._save_stamps = bool(save_stamps)

        # Logging
        self._w_log = w_log

        # handle provided, but empty pos_params (for use within
        # CosmoStat's ShapePipe)
        if pos_params:
            if not len(pos_params) == 2:
                raise ValueError(
                    f"{len(pos_params)} position parameters were passed on; "
                    + "there should be exactly two."
                )
            self._pos_params = pos_params
        else:
            self._pos_params = None
        self.gal_pos = None
        self.interp_PSFs = None
        self.galaxy_PSFs = None
        self.galaxy_zeroflux_PSFs = None

        self._img_number = img_number

    def process(self):
        """Process.

        Process the PSF interpolation single-epoch run.

        """
        if self.gal_pos is None:
            self._get_galaxy_positions()

        if self.interp_PSFs is None:
            self._interpolate(galaxy_slot(self._galaxies_held_out))

        if isinstance(self.interp_PSFs, str) and self.interp_PSFs == NOT_ENOUGH_STARS:
            self._w_log.info(
                "Not enough stars to interpolate the psf in the file "
                + f"{self._dotpsf_path}."
            )
        elif isinstance(self.interp_PSFs, str) and self.interp_PSFs == BAD_CHI2:
            self._w_log.info(
                f"Bad chi2 for the psf model in the file {self._dotpsf_path}."
            )
        elif (
            isinstance(self.interp_PSFs, str)
            and self.interp_PSFs == FILE_NOT_FOUND
        ):
            self._w_log.info(f"Psf model file {self._dotpsf_path} not found.")
        else:
            if self._compute_shape:
                self._get_psfshapes(
                    local_wcs_list(self._galcat_wcs(), self.gal_pos)
                )

            self._write_output()

    def _get_position_parameters(self):
        """Get Position Parameters.

        Read position parameters from ``.psf`` file.

        """
        dotpsf = file_io.FITSCatalogue(self._dotpsf_path)
        dotpsf.open()
        self._pos_params = [
            dotpsf.get_header()["POLNAME1"],
            dotpsf.get_header()["POLNAME2"],
        ]
        dotpsf.close()

    def _get_galaxy_positions(self):
        """Get Galaxy Positions.

        Extract galaxy positions from galaxy catalogue.

        """
        if self._pos_params is None:
            self._get_position_parameters()

        galcat = file_io.FITSCatalogue(self._galcat_path, SEx_catalogue=True)
        galcat.open()

        try:
            data = galcat.get_data()
            x_col = data[self._pos_params[0]]
            y_col = data[self._pos_params[1]]
            self.gal_pos = (
                np.column_stack([x_col, y_col]).astype(float)
                if len(x_col) > 0
                else np.empty((0, 2), dtype=float)
            )
            self._w_log.info(
                f"Read {self.gal_pos.shape[0]} positions from galaxy catalog"
            )

        except KeyError as detail:
            # extract erroneous position parameter from original exception
            err_pos_param = detail.args[0][4:-15]
            pos_param_err = (
                f"Required position parameter {err_pos_param}"
                + "was not found in galaxy catalog. Leave "
                + "pos_params (or EXTRA_CODE_OPTION) blank to "
                + "read them from .psf file."
            )
            raise KeyError(pos_param_err)
        galcat.close()

    def interpsfex(
        self,
        dotpsfpath,
        pos,
        offsets=None,
        reserve_verdict=False,
        star_field_slot=GALAXY_SLOT,
        chrom_sed=None,
    ):
        """Interpolate PSFEx.

        Use PSFEx generated model to perform spatial PSF interpolation, and
        return the PSFs as native-pixel stamps whatever the model's sampling
        (``PSF_SAMP``); see :func:`native_psf_stamps`.

        @sc [decision:star_selection_psf.psf_rendering]

        @sc [decision:star_selection_psf.psf_acceptance_thresholds,label:gate] psf-gate-path-specific-output
        Validation logs a rejected gate and skips writing validation output;
        the multi-epoch science path logs the same sentinel and skips that CCD
        so affected objects lose its epoch.

        @sc [decision:star_selection_psf.psf_reserve_gate,label:gate] reserve-verdict-from-validation
        The reserve-star verdict is decided once, by the validation pass
        (:meth:`_judge_reserve`), and lives in the ``.psf`` header as
        ``RSV_OK``; the multi-epoch path reads it here and never re-judges. A
        header without ``RSV_OK`` was not judged and passes.

        Parameters
        ----------
        dotpsfpath : str
            Path to ``.psf`` file (PSFEx output)
        pos : numpy.ndarray
            Positions where the PSF model should be evaluated
        offsets : numpy.ndarray, optional
            ``(N, 2)`` sub-pixel ``(dx, dy)`` of each PSF centre from its
            stamp centre; ``None`` centres every stamp
        reserve_verdict : bool, optional
            If ``True``, also decline a model whose header carries a failed
            reserve-star verdict (``RSV_OK = F``)
        star_field_slot : int, optional
            For a model with a star field
            (:mod:`~shapepipe.modules.psfex_reg_package.star_field`), which of
            its ``*_SLOT`` to evaluate (default ``GALAXY_SLOT``)

        Returns
        -------
        numpy.ndarray or str
            Array of native-pixel PSF stamps, one per requested position, or
            the sentinel of the gate that declined the model

        """
        return evaluate_psfex(
            dotpsfpath,
            pos,
            star_thresh=self._star_thresh,
            chi2_thresh=self._chi2_thresh,
            offsets=offsets,
            reserve_verdict=reserve_verdict,
            star_field_slot=star_field_slot,
            chrom_sed=chrom_sed,
            w_log=self._w_log,
        )

    def _interpolate(self, star_field_slot, chrom_sed=None):
        """Interpolate.

        Run Sheldon and Rykoff's PSFEx interpolator method at the desired
        positions. ``star_field_slot`` is passed to :meth:`interpsfex`.

        """
        self.interp_PSFs = self.interpsfex(
            self._dotpsf_path,
            self.gal_pos,
            offsets=self._stamp_offsets() if self._stamp_phase else None,
            star_field_slot=star_field_slot,
            chrom_sed=chrom_sed,
        )

    def _interpolate_galaxy_psf(self, chrom_sed=None, reference_flux=False):
        """The PSF galaxies receive (:func:`evaluate_galaxy_psf`), at the
        desired positions."""
        exp, _, ccd = self._img_number.lstrip("-").rpartition("-")
        return evaluate_galaxy_psf(
            self._dotpsf_path,
            exp,
            ccd,
            self.gal_pos,
            held_out=self._galaxies_held_out,
            reference_flux=reference_flux,
            offsets=self._stamp_offsets() if self._stamp_phase else None,
            star_thresh=self._star_thresh,
            chi2_thresh=self._chi2_thresh,
            chrom_sed=chrom_sed,
            w_log=self._w_log,
        )

    def _stamp_offsets(self):
        """Stamp Offsets.

        Sub-pixel offsets of the catalogue positions from the centres of the
        catalogue's SExtractor ``VIGNET`` stamps, which are what the PSF is
        compared with on the single-exposure paths: validation measures star
        ``VIGNET`` and PSF with HSM side by side, each with the local WCS at
        the star's ``XWIN_IMAGE``. Rendered at that offset, the PSF stamp is
        the model's image of the star as sampled in its ``VIGNET``, which is
        also how PSFEx maps its model onto a training star. The positions must
        be 1-indexed image coordinates (``XWIN_IMAGE``, ``YWIN_IMAGE``); see
        :func:`sextractor_vignet_offsets`.

        Returns
        -------
        numpy.ndarray
            ``(N, 2)`` ``(dx, dy)`` offsets in pixels.

        """
        galcat = file_io.FITSCatalogue(self._galcat_path, SEx_catalogue=True)
        galcat.open()
        data = galcat.get_data()
        barycentre = np.column_stack((data["X_IMAGE"], data["Y_IMAGE"]))
        galcat.close()
        return sextractor_vignet_offsets(self.gal_pos, barycentre)

    def _get_psfshapes(self, wcs_list=None):
        """Get PSF Shapes.

        Compute shapes of PSF at galaxy positions using HSM.

        Parameters
        ----------
        wcs_list : list of galsim.BaseWCS, optional
            Local WCS at each object position (see :func:`local_wcs_list`). When
            provided, HSM adaptive moments are measured directly in world
            coordinates (``use_sky_coords=True``), so the ``g1``/``g2``/``sigma``
            returned are already in sky coordinates and need no post-hoc
            rotation. When ``None``, moments are measured in the pixel frame.

        Notes
        -----
        In addition to the second-moment shape, the spin-2 fourth-moment
        combinations and galsim's spin-0 ``moments_rho4`` are stored (the
        ``M4_1``, ``M4_2``, ``RHO4`` slots of ``_HSM_ROW``). With a ``wcs_list`` these are computed in the
        world frame so they are invariant to the CCD orientation; see
        :func:`_fourth_moments`.

        """
        self.psf_shapes = _compute_psf_shapes_batch(self.interp_PSFs, wcs_list)

    def _write_output(self):
        """Write Output.

        Save computed PSFs to a FITS file.

        """
        output = file_io.FITSCatalogue(
            self._output_path + self._img_number + ".fits",
            open_mode=file_io.BaseCatalogue.OpenMode.ReadWrite,
            SEx_catalogue=True,
        )

        if self._compute_shape:
            data = {
                "VIGNET": self.interp_PSFs,
                **_hsm_columns(self.psf_shapes, "PSF"),
            }
        else:
            data = {"VIGNET": self.interp_PSFs}
        output.save_as_fits(data, sex_cat_path=self._galcat_path)

    def process_validation(self, psfex_cat_path=None):
        """Process Validation.

        Measure the validation stars and three PSFs at each of them, rendered at
        the star's position, sub-pixel phase and colour:

        - ``interp_PSFs``, the model fitted without the reserve; this feeds the
          validation gate;
        - ``galaxy_PSFs``, the model galaxies receive, at the reference
          magnitude ``interp_PSFs`` is evaluated at, so that the two differ by
          the pull of the reserve alone;
        - ``galaxy_zeroflux_PSFs``, the model galaxies receive as
          :meth:`process_me` evaluates it, in the zero-flux limit of the
          brighter-fatter effect.

        The last two are equal for a model without flux dependence. With
        ``galaxies_held_out`` the model galaxies receive is ``interp_PSFs``'s,
        and with ``SP_TRUE_PSF_DIR`` it is the simulation's input model
        (:func:`evaluate_galaxy_psf`). Otherwise all three are equal for a model
        without a ``STAR_FIELD``. A given model that depends on flux and lacks
        the reference-magnitude slot leaves ``galaxy_PSFs`` ``None`` and its
        moments NaN, flagged as failed.

        Parameters
        ----------
        psfex_cat_path : str, optional
            Path to PSFEx catalogue (omitted in standalone zero-PSFEx modes)

        """
        if psfex_cat_path is not None and not os.path.isfile(psfex_cat_path):
            raise ValueError(f"Cound not find file {psfex_cat_path}.")

        if self.gal_pos is None:
            self._get_galaxy_positions()

        if self.interp_PSFs is None:
            chrom_sed = None
            if self._gaia_cat:
                from shapepipe.modules.jax_psf_package.colour_term import (
                    gaia_star_spectral_moments,
                    load_exposure_gaia_colours,
                )

                cat_tmp = file_io.FITSCatalogue(self._galcat_path, SEx_catalogue=True)
                cat_tmp.open()
                data_tmp = cat_tmp.get_data()
                ra_s = np.copy(data_tmp["XWIN_WORLD"])
                dec_s = np.copy(data_tmp["YWIN_WORLD"])
                mag_s = np.copy(data_tmp["MAG_AUTO"])
                cat_tmp.close()
                bp_rp = load_exposure_gaia_colours(
                    self._gaia_cat, ra_s, dec_s, w_log=self._w_log
                )
                chrom_sed = gaia_star_spectral_moments(bp_rp, mag_r=mag_s)
            self.galaxy_zeroflux_PSFs = self._interpolate_galaxy_psf(chrom_sed)
            try:
                self.galaxy_PSFs = self._interpolate_galaxy_psf(
                    chrom_sed, reference_flux=True
                )
            except MissingStarFieldSlot as err:
                self._w_log.warning(f"No HSM_*_PSF_GAL moments: {err}")
            self._interpolate(HELD_OUT_SLOT, chrom_sed)

        if isinstance(self.interp_PSFs, str) and self.interp_PSFs == NOT_ENOUGH_STARS:
            self._w_log.info(
                "Not enough stars to interpolate the psf in the file "
                + f"{self._dotpsf_path}."
            )
        elif isinstance(self.interp_PSFs, str) and self.interp_PSFs == BAD_CHI2:
            self._w_log.info(
                f"Bad chi2 for the psf model in the file {self._dotpsf_path}."
            )
        elif (
            isinstance(self.interp_PSFs, str)
            and self.interp_PSFs == FILE_NOT_FOUND
        ):
            self._w_log.info(f"Psf model file {self._dotpsf_path} not found.")
        else:
            star_cat = file_io.FITSCatalogue(
                self._galcat_path,
                SEx_catalogue=True,
            )
            star_cat.open()
            raw_cat = star_cat.get_data()
            star_dict = {}
            star_vign = np.copy(raw_cat["VIGNET"])
            star_dict["NUMBER"] = np.copy(raw_cat["NUMBER"])
            star_dict["X"] = np.copy(raw_cat["XWIN_IMAGE"])
            star_dict["Y"] = np.copy(raw_cat["YWIN_IMAGE"])
            star_dict["RA"] = np.copy(raw_cat["XWIN_WORLD"])
            star_dict["DEC"] = np.copy(raw_cat["YWIN_WORLD"])
            star_dict["MAG"] = np.copy(raw_cat["MAG_AUTO"])
            star_dict["SNR"] = np.copy(raw_cat["SNR_WIN"])
            star_names = set(raw_cat.dtype.names or ())
            if "GAIA_BINARY" in star_names:
                star_dict["GAIA_BINARY"] = np.asarray(
                    raw_cat["GAIA_BINARY"], dtype=np.int16
                ).copy()
            else:
                star_dict["GAIA_BINARY"] = np.zeros(
                    len(star_dict["NUMBER"]), dtype=np.int16
                )
            star_cat.close()

            wcs_list = local_wcs_list(
                self._galcat_wcs(),
                np.column_stack((star_dict["X"], star_dict["Y"])),
            )

            self._get_psfshapes(wcs_list)
            self.galaxy_psf_shapes = (
                _failed_shapes(len(self.gal_pos))
                if self.galaxy_PSFs is None
                else _compute_psf_shapes_batch(self.galaxy_PSFs, wcs_list)
            )
            self.galaxy_zeroflux_psf_shapes = _compute_psf_shapes_batch(
                self.galaxy_zeroflux_PSFs, wcs_list
            )
            self._get_starshapes(
                without_star_sky(
                    star_vign,
                    np.column_stack((star_dict["X"], star_dict["Y"])),
                    self._dotpsf_path,
                ),
                wcs_list,
            )

            if self._judge_reserve(star_dict.get("GAIA_BINARY")):
                self._write_output_validation(star_dict)

    def _judge_reserve(self, gaia_binary=None):
        """Judge Reserve Stars.

        Measure the reserve stars against the PSF model
        (:func:`reserve_star_stats`), record the statistics in the ``.psf``
        header and, with a ``reserve_gate``, judge the model.

        @sc [decision:star_selection_psf.psf_reserve_gate]
        Reserve stars are the held-out certain single stars
        (``GAIA_BINARY`` = 0); binaries (1) and stars not certainly single (2,
        which enter the PSF shape fit) stay out.
        The header gains ``RSV_N``, ``RSV_DG`` and ``RSV_DT`` (the star count
        and median residuals) and, when the gate is configured, the verdict
        ``RSV_OK``, which the multi-epoch pass obeys (see
        :meth:`interpsfex`). A rejected model gets no validation output, as
        for the other acceptance gates, so its stars stay out of the star
        catalogue and its CCD out of the validated-PSF maps. A model given
        with ``SP_GIVEN_PSF_DIR`` keeps the verdict in its header.

        Returns
        -------
        bool
            ``False`` if the gate rejects the model, ``True`` otherwise

        """
        if os.environ.get("SP_GIVEN_PSF_DIR"):
            return fits.getheader(self._dotpsf_path, 1).get("RSV_OK", True)
        if gaia_binary is not None:
            certain_single = np.asarray(gaia_binary) == 0
            n, median_dg, median_dT = reserve_star_stats(
                self.star_shapes[certain_single],
                self.psf_shapes[certain_single],
            )
        else:
            n, median_dg, median_dT = reserve_star_stats(
                self.star_shapes, self.psf_shapes
            )
        # FITS headers hold no NaN: the medians are written when defined
        cards = {"RSV_N": (n, "reserve stars with valid HSM moments")}
        if n:
            cards["RSV_DG"] = (median_dg, "median |g_star - g_psf|")
            cards["RSV_DT"] = (median_dT, "median |T_star - T_psf| / T_star")
        passed = True
        if self._reserve_gate is not None:
            passed = reserve_gate_passes(
                n, median_dg, median_dT, **self._reserve_gate
            )
            cards["RSV_OK"] = (passed, "PSF model passes the reserve-star gate")
        with fits.open(self._dotpsf_path, mode="update") as hdu_list:
            hdu_list[1].header.update(cards)

        verdict = (
            "not judged" if self._reserve_gate is None
            else "passed" if passed
            else "failed, CCD rejected"
        )
        self._w_log.info(
            f"Reserve-star gate {verdict} for {self._dotpsf_path}: "
            + f"{n} stars, median |dg| = {median_dg:.4f}, "
            + f"median |dT/T| = {median_dT:.4f}"
        )
        return passed

    def _get_starshapes(self, star_vign, wcs_list=None):
        """Get Star Shapes.

        Compute shapes of stars at stars positions using HSM.

        Parameters
        ----------
        star_vign : numpy.ndarray
            Array containing the star's vignets.
        wcs_list : list of galsim.BaseWCS, optional
            Local WCS at each star position; see :meth:`_get_psfshapes`. When
            provided, moments are measured in world coordinates
            (``use_sky_coords=True``).

        Notes
        -----
        As in :meth:`_get_psfshapes`, the spin-2 fourth-moment combinations and
        galsim's ``moments_rho4`` are stored (the ``M4_1``, ``M4_2``, ``RHO4``
        slots of ``_HSM_ROW``),
        world-frame when a ``wcs_list`` is given. Masked pixels are zeroed before
        the fourth-moment sum so they do not contribute.

        """
        if import_fail:
            raise ImportError("Galsim is required to get shapes information")

        if len(star_vign) == 0:
            self.star_shapes = np.empty((0, len(_HSM_ROW)), dtype=float)
            return

        masks = np.zeros_like(star_vign)
        masks[np.where(star_vign == -1e30)] = 1

        if wcs_list is not None:
            star_moms = [
                hsm.FindAdaptiveMom(
                    Image(star, wcs=wcs),
                    badpix=Image(mask),
                    strict=False,
                    use_sky_coords=True,
                )
                for star, mask, wcs in zip(star_vign, masks, wcs_list)
            ]
        else:
            star_moms = [
                hsm.FindAdaptiveMom(
                    Image(star), badpix=Image(mask), strict=False
                )
                for star, mask in zip(star_vign, masks)
            ]
            wcs_list = [None] * len(star_vign)

        self.star_shapes = np.array(
            [
                _hsm_row(np.where(mask == 1, 0.0, star), moms, wcs)
                for star, mask, moms, wcs in zip(
                    star_vign, masks, star_moms, wcs_list
                )
            ]
        )

    def _galcat_wcs(self):
        """Galaxy Catalogue WCS.

        Read the CCD image WCS from the SExtractor FITS_LDAC galaxy catalogue.
        The original image header is stored as a card list in the ``LDAC_IMHEAD``
        HDU (HDU 1).

        Returns
        -------
        galsim.AstropyWCS
            WCS of the CCD the stars/PSFs live on.

        """
        with fits.open(self._galcat_path, memmap=False) as hdu_list:
            header = fits.Header.fromstring(
                "\n".join(hdu_list[1].data[0][0]), sep="\n"
            )
        return galsim.AstropyWCS(header=header)

    def _write_output_validation(self, star_dict):
        """Write Output Validation.

        Save computed PSFs and stars to fits file.

        @sc [label:schema] star-key-unique
        Each row carries the exposure ID, CCD and zero-based ordinal within
        that CCD, so their tuple is unique. Exposure IDs remain strings to
        preserve leading zeros. Both merges reconstruct these fields for older
        files; test_star_key_unique checks the merged rows and
        test_validation_writer_emits_star_keys checks the emitter.

        @sc [label:schema] psfex-validation-hsm-columns
        Writes ``_hsm_columns`` for ``PSF`` (the model fitted without the
        held-out reserve), ``PSF_GAL`` (the model galaxies receive, at the same
        reference magnitude), ``PSF_GAL_ZEROFLUX`` (that model in the zero-flux
        limit galaxies receive it in) and ``STAR``, the exact ``HSM_*`` set
        ``MergeStarCatPSFEX.process`` reads; add or rename on both sides
        together (``test_hsm_column_seams``).

        Parameters
        ----------
        star_dict : dict
            Dictionary containing star information

        """
        output = file_io.FITSCatalogue(
            self._output_path_validation + self._img_number + ".fits",
            open_mode=file_io.BaseCatalogue.OpenMode.ReadWrite,
            SEx_catalogue=True,
        )

        data = {
            **_hsm_columns(self.psf_shapes, "PSF"),
            **_hsm_columns(self.galaxy_psf_shapes, "PSF_GAL"),
            **_hsm_columns(
                self.galaxy_zeroflux_psf_shapes, "PSF_GAL_ZEROFLUX"
            ),
            **_hsm_columns(self.star_shapes, "STAR"),
            **star_dict,
        }

        # The runner's file number is -<exposure>-<CCD>.
        exp, ccd = self._img_number.lstrip("-").rsplit("-", 1)
        if not exp or not ccd.isdigit():
            raise ValueError(f"invalid exposure/CCD identifier: {self._img_number!r}")
        n_rows = len(data["NUMBER"])
        data["EXP_ID"] = np.full(n_rows, exp)
        data["CCD_NB"] = np.full(n_rows, int(ccd), dtype=np.int32)
        data["SOURCE_ORDINAL"] = np.arange(n_rows, dtype=np.int64)

        output.save_as_fits(data, sex_cat_path=self._galcat_path)

    def process_me(self, dot_psf_dirs, dot_psf_pattern, f_wcs_path):
        """Process Multi-Epoch.

        Process multi-epoc PSF interpolation.

        With ``stamp_phase``, each epoch's PSF is rendered at the sub-pixel
        offset of the object from the centre of that epoch's galaxy stamp.
        The vignetmaker cuts the stamp around ``numpy.round`` of the object's
        0-indexed exposure position, projected from the same
        ``POSITION_PARAMS`` through the same exposure WCS
        (:func:`shapepipe.modules.vignetmaker_package.vignetmaker.get_stamps`),
        so the offset is ``gal_pos - round(gal_pos)``: the vignette's
        ``OFFSET``, in ``(x, y)`` order. The PSF stamp is then the model's
        image of a point source at the object's centroid, sampled on the
        galaxy stamp's pixel grid. ngmix metacal turns both stamps into
        ``InterpolatedImage`` profiles centred on their stamp centres and
        divides one by the other, so for a point-like galaxy the
        deconvolution is exact at every sampling and the deconvolved galaxy
        sits at the stamp centre, a sub-pixel distance from the ngmix
        centroid prior, which is placed at the ``OFFSET``
        (``centroid_source="wcs"``). With centred PSFs the deconvolved galaxy
        sits at the ``OFFSET``, and the aliased high frequencies of an
        undersampled PSF do not match the galaxy's.

        Parameters
        ----------
        dot_psf_dirs : list
            Paths to the directory containing the ``.psf`` files
        dot_psf_pattern : str
            Common pattern of the ``.psf`` files
        f_wcs_path : str
            Path to the log file containing the WCS for each CCDs

        """
        if not any(os.path.exists(dot_psf_dir) for dot_psf_dir in dot_psf_dirs):
            raise ValueError("Cound not find any dot psf directory.")

        self._dot_psf_dirs = dot_psf_dirs

        self._dot_psf_pattern = dot_psf_pattern

        if os.path.isfile(f_wcs_path):
            from shapepipe.pipeline.sqlite_store import ImmutableSqliteDict

            self._f_wcs_file = ImmutableSqliteDict(f_wcs_path)
        else:
            raise ValueError(f"Cound not find file {f_wcs_path}.")

        if self.gal_pos is None:
            self._get_galaxy_positions()

        output_dict = self._interpolate_me()

        self._write_output_me(output_dict)

    def _interpolate_me(self):
        """Interpolate Multi-Epoch.

        Interpolate PSFs for multi-epoch run.

        @sc [label:schema] psfex-me-shapes-columns
        The per-epoch ``SHAPES`` dict is ``_hsm_columns(row, "PSF")`` and
        must carry every column ``make_cat._save_psf_data`` copies into
        ``HSM_*_PSF_n`` (``test_hsm_column_seams`` checks the superset).

        Raises
        ------
        KeyError
            If 'N_EPOCH' key not in input catalogue

        Returns
        -------
        dict
            Dictionnary containing object Ids, the interpolated PSFs and shapes
            (optionally)

        """
        cat = file_io.FITSCatalogue(self._galcat_path, SEx_catalogue=True)
        cat.open()

        all_id = np.copy(cat.get_data()["NUMBER"])
        key_ne = "N_EPOCH"
        if key_ne not in cat.get_data().dtype.names:
            raise KeyError(
                f"Key {key_ne} not found in input galaxy catalogue"
                + f" {self._galcat_path}, needed for"
                + " PSF interpolation to multi-epoch data; run previous module"
                + " (SExtractor) in multi-epoch mode"
            )

        list_ext_name = cat.get_ext_name()
        hdu_ind = [
            idx
            for idx in range(len(list_ext_name))
            if "EPOCH" in list_ext_name[idx]
        ]

        tile_sed = load_tile_sed(
            cat.get_data(),
            self._img_number,
            self._frostz_sed,
            self._w_log,
            chromatic=self._chromatic_psf,
            dust_map=self._dust_map,
        )

        from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor

        output_dict = {id_tmp: {} for id_tmp in all_id}
        ccd_tasks = []
        exp_meta = {}
        for hdu_index in hdu_ind:
            try:
                data = cat.get_data(hdu_index)
            except Exception:
                msg = (
                    f"Error while rading file {self._galcat_path} at HDU "
                    + f" {hdu_index}. File might have been truncated."
                )
                print(msg)
                self._w_log.info(msg)
                raise

            exp_names = data["EXP_NAME"]
            if len(exp_names) == 0:
                self._w_log.info(
                    "No object detected from exp {exp_name}, hdu #{hdu_index}"
                )
                continue

            exp_name = str(exp_names[0])
            ccd_col = np.asarray(data["CCD_N"])
            ccd_list = sorted(set(int(c) for c in ccd_col if int(c) != -1))
            exp_meta[exp_name] = {
                "n_ccd_total": len(ccd_list),
                "n_ccd_valid": 0,
                "n_ccd_reserve": 0,
                "n_psf": 0,
            }
            for ccd in ccd_list:
                dot_psf_path = None
                for dot_psf_dir in self._dot_psf_dirs:
                    cand = (
                        f"{dot_psf_dir}/{self._dot_psf_pattern}-{exp_name}"
                        + f"-{ccd}.psf"
                    )
                    if os.path.exists(cand):
                        dot_psf_path = cand
                        break
                if dot_psf_path is None:
                    self._w_log.info(
                        f"No .psf file found for exposure {exp_name} and"
                        + f" ccd {ccd}"
                    )
                    continue
                ind_obj = np.flatnonzero(ccd_col == ccd)
                wcs_obj = self._f_wcs_file[exp_name][ccd]["WCS"]
                ccd_tasks.append((exp_name, ccd, dot_psf_path, ind_obj, wcs_obj))

        self._f_wcs_file.close()
        cat.close()

        ctx_data = (
            all_id,
            self.gal_pos,
            tile_sed,
            self._stamp_phase,
            self._star_thresh,
            self._chi2_thresh,
            self._compute_shape,
            self._galaxies_held_out,
            self._save_stamps,
        )

        n_workers = min(8, threads.claimed())
        if n_workers > 1 and len(ccd_tasks) > 1:
            n_pool = min(n_workers, len(ccd_tasks))
            # GalSim FindAdaptiveMom holds the Python GIL, so forked worker
            # processes scale linearly across cores when single-threaded on Linux.
            if sys.platform == "linux" and threading.active_count() == 1:
                global _ME_INTERP_CTX
                _ME_INTERP_CTX = ctx_data
                try:
                    ctx = multiprocessing.get_context("fork")
                    with ProcessPoolExecutor(
                        max_workers=n_pool, mp_context=ctx
                    ) as pool:
                        results = list(pool.map(_run_ccd_fork_worker, ccd_tasks))
                finally:
                    _ME_INTERP_CTX = None
            else:
                with ThreadPoolExecutor(max_workers=n_pool) as pool:
                    results = list(
                        pool.map(
                            lambda t: _eval_ccd_task(
                                t, ctx_data, w_log=self._w_log
                            ),
                            ccd_tasks,
                        )
                    )
        else:
            results = [
                _eval_ccd_task(t, ctx_data, w_log=self._w_log)
                for t in ccd_tasks
            ]

        for (
            exp_name,
            ccd,
            dot_psf_path,
            obj_id,
            psfs,
            shapes,
            off_rc,
            log_msgs,
        ) in results:
            for level, msg in log_msgs:
                getattr(self._w_log, level)(msg)
            if isinstance(obj_id, str):
                status = obj_id
                if status == NOT_ENOUGH_STARS:
                    self._w_log.info(
                        f"Not enough stars found on ccd {ccd} of "
                        + f"exposure {exp_name}. Object inside this ccd will "
                        + "lose an epoch."
                    )
                elif status == BAD_CHI2:
                    self._w_log.info(
                        f"Bad chi2 for the psf model in the ccd {ccd} of the "
                        + f"exposure {exp_name}. Object inside this ccd will "
                        + "lose an epoch."
                    )
                elif status == BAD_RESERVE:
                    self._w_log.info(
                        f"Psf model in the ccd {ccd} of the exposure "
                        + f"{exp_name} failed the reserve-star gate. Object "
                        + "inside this ccd will lose an epoch."
                    )
                    exp_meta[exp_name]["n_ccd_reserve"] += 1
                elif status == FILE_NOT_FOUND:
                    self._w_log.info(
                        f"Psf model file {dot_psf_path} not found. "
                        + "Object inside this ccd will lose an epoch."
                    )
                continue

            exp_meta[exp_name]["n_ccd_valid"] += 1
            exp_meta[exp_name]["n_psf"] += len(obj_id)
            key = f"{exp_name}-{ccd}"
            for k in range(len(obj_id)):
                entry = {}
                if psfs is not None:
                    entry["VIGNET"] = psfs[k]
                if off_rc is not None:
                    entry["OFFSET"] = off_rc[k]
                if shapes is not None:
                    entry["SHAPES"] = _hsm_columns(shapes[k], "PSF")
                output_dict[obj_id[k]][key] = entry

        for exp_name, m in exp_meta.items():
            if m["n_psf"] > 0:
                self._w_log.info(
                    f"Exposure {exp_name}: {m['n_psf']} PSFs from"
                    + f" {m['n_ccd_valid']}/{m['n_ccd_total']} CCDs"
                    + f" ({m['n_ccd_reserve']} rejected by the reserve-star gate)"
                )
            else:
                self._w_log.info(
                    f"All CCDs skipped for exposure {exp_name} "
                    + "(no valid PSF model); epoch excluded from output"
                )

        n_empty = 0
        for id_tmp in all_id:
            if not output_dict[id_tmp]:
                output_dict[id_tmp] = "empty"
                n_empty += 1

        self._w_log.info(f"{n_empty}/{len(all_id)} PSFs are empty")

        return output_dict

    def _write_output_me(self, output_dict):
        """Write Output Multi-Epoch.

        Save computed PSFs to a SqliteDict-compatible SQLite store in bulk.

        Parameters
        ----------
        output_dict : dict
            Dictionnary of outputs to save

        """
        from shapepipe.pipeline.sqlite_store import write_sqlitedict

        write_sqlitedict(
            self._output_path + self._img_number + ".sqlite",
            output_dict,
        )


_ME_INTERP_CTX = None


class _LogBuffer:
    """Capture logger calls in a forked worker for replay in the parent."""

    def __init__(self):
        self.messages = []

    def info(self, msg, *args):
        self.messages.append(("info", msg % args if args else msg))

    def warning(self, msg, *args):
        self.messages.append(("warning", msg % args if args else msg))

    def error(self, msg, *args):
        self.messages.append(("error", msg % args if args else msg))


def _eval_ccd_task(task, ctx_data, w_log=None):
    """Evaluate one CCD's PSF stamps and optional HSM shapes."""
    (
        all_id,
        gal_pos_all,
        tile_sed,
        stamp_phase,
        star_thresh,
        chi2_thresh,
        compute_shape,
        galaxies_held_out,
        *extra,
    ) = ctx_data
    save_stamps = extra[0] if extra else True
    exp_name, ccd, dot_psf_path, ind_obj, wcs_obj = task
    obj_id = all_id[ind_obj]
    gal_pos = np.array(
        wcs_obj.all_world2pix(
            gal_pos_all[:, 0][ind_obj],
            gal_pos_all[:, 1][ind_obj],
            0,
        )
    ).T
    # The PSF is fitted, and galsim linearises the WCS, at positions that count
    # pixels from 1; vignetmaker rounds those counted from 0 to cut the stamp.
    gal_pos_wcs = gal_pos + 1.0
    stamp_off = gal_pos - np.round(gal_pos) if stamp_phase else None
    chrom_sed = (
        (
            tile_sed["b_ln"][ind_obj],
            tile_sed["v_dcr_45"][ind_obj],
            tile_sed["valid"][ind_obj],
        )
        if tile_sed is not None
        else None
    )
    buf = None
    logger = w_log
    if logger is None:
        buf = _LogBuffer()
        logger = buf
    psfs = evaluate_galaxy_psf(
        dot_psf_path,
        exp_name,
        ccd,
        gal_pos_wcs,
        held_out=galaxies_held_out,
        star_thresh=star_thresh,
        chi2_thresh=chi2_thresh,
        offsets=stamp_off,
        reserve_verdict=True,
        chrom_sed=chrom_sed,
        w_log=logger,
    )
    msgs = buf.messages if buf is not None else ()
    if isinstance(psfs, str):
        return (exp_name, ccd, dot_psf_path, psfs, None, None, None, msgs)
    shapes = (
        _compute_psf_shapes_batch(psfs, local_wcs_list(wcs_obj, gal_pos_wcs))
        if compute_shape
        else None
    )
    if not save_stamps:
        return (exp_name, ccd, dot_psf_path, obj_id, None, shapes, None, msgs)
    off_rc = stamp_off[:, ::-1] if stamp_off is not None else None
    return (exp_name, ccd, dot_psf_path, obj_id, psfs, shapes, off_rc, msgs)


def _run_ccd_fork_worker(task):
    """Fork-pool entry point delegating to :func:`_eval_ccd_task`."""
    return _eval_ccd_task(task, _ME_INTERP_CTX, w_log=None)
