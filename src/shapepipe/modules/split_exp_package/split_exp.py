"""SPLIT EXPOSURE.

Class to split single-exposure multi-CCD mosaic images into single-exposure
single-CCD files, one HDU per CCD.

This module splits the different CCDs (HDUs in FITS files) of a
single exposure into separate files.

:Author: Axel Guinot

"""

import io
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS

from shapepipe.modules.split_exp_package.readout_pickup import subtract_pickup
from shapepipe.modules.split_exp_package.serial_cti import correct_serial_cti
from shapepipe.pipeline import file_io


class SplitExposures(object):
    """Split Exposures.

    Parameters
    ----------
    input_file_list : list
        Input file paths, typically image, weight, and flag
    output_dir : str
        Output directory
    file_number_string : str
        Input file identified
    output_suffix : str
        Output file suffix
    n_hdu : int
        Number of HDUs (CCDs) of input files
    correct_serial_cti : bool, optional
        Undo MegaCam serial CTI in place after readout pickup subtraction

    """

    def __init__(
        self,
        input_file_list,
        output_dir,
        file_number_string,
        output_suffix,
        n_hdu,
        correct_serial_cti=False,
    ):

        self._input_file_list = input_file_list
        self._output_dir = output_dir
        self._file_number_string = file_number_string
        self._output_suffix = output_suffix
        self._n_hdu = n_hdu
        self._correct_serial_cti = bool(correct_serial_cti)

    def process(self):
        """Process.

        Process the splitting of single-exposure images.

        """
        for exp_path, output_suffix in zip(
            self._input_file_list, self._output_suffix
        ):

            transf_int = "flag" in output_suffix
            save_header = "image" in output_suffix

            self.create_hdus(exp_path, output_suffix, transf_int, save_header)

    def create_hdus(self, exp_path, output_suffix, transf_int, save_header):
        """Create HDUs.

        Split a single exposures CCDs into separate files.

        @sc [decision:preparation.ccd_split_extent,label:convention] split-all-hdus-or-raise
        Every one of the N_HDU (40) CCDs, the ear CCDs 36-39 included, is
        written and becomes a candidate epoch; any other HDU count raises
        rather than splitting a partial exposure. The file suffix ``-<idx-1>``
        and the header list index are the same 0-based CCD number that becomes
        CCD_N downstream.

        @sc [decision:preparation.astrometric_solution_source,label:convention] wcs-from-delivered-header
        The initial WCS written at split time is ``WCS(header)`` of the delivered
        CCD header; on data ``exp_psf`` refits each CCD's TPV WCS to Gaia DR4 at
        ``MJD-OBS`` before tile merging and downstream consumers read it.

        @sc [decision:preparation.readout_pickup,label:convention] pickup-subtracted-before-split
        The images written here are the delivered ones less the readout
        electronics' pickup, for everything that reads exposures (including our
        own stacked r coadd). Weights, flags and delivered u coadds are as
        delivered.

        @sc [decision:preparation.serial_cti,label:convention] serial-cti-corrected-before-split
        When enabled, pixel-level inverse serial CTI correction runs in place
        after readout pickup subtraction on full untrimmed (4644, 2112) MegaCam
        exposures; trimmed (4612, 2048) chips, weights, flags and delivered
        coadds are untouched.

        Parameters
        ----------
        exp_path : str
            Path to the single exposure
        output_suffix : str
            Suffix for the output file
        transf_int : bool
            Set data types to int if ``True``
        save_header : bool
            Save WCS information if ``True``

        """
        header_file = np.zeros(self._n_hdu, dtype="O")

        def _read_hdu_data(hdu, idx):
            try:
                data = hdu.data
            except TypeError as e:
                msg = (
                    f"Error retrieving data of HDU #{idx} of image {exp_path}."
                    + f" Check if image file is complete."
                )
                print(msg, e)
                raise
            # Evict Astropy's per-HDU cached array to keep peak RSS bounded.
            hdu.__dict__.pop("data", None)
            return data

        def _write_ccd(idx, d, h):
            if transf_int:
                d = d.astype(np.int16)
            file_name = (
                f"{self._output_dir}/{output_suffix}"
                + f"{self._file_number_string}-{str(idx-1)}.fits"
            )
            new_file = file_io.FITSCatalogue(
                file_name, open_mode=file_io.BaseCatalogue.OpenMode.ReadWrite
            )
            new_file.save_as_fits(data=d, image=True, image_header=h)
            if save_header:
                try:
                    w = WCS(h)
                except Exception:
                    print(f"WCS error for file {exp_path}")
                    raise
                header_file[idx - 1] = {"WCS": w, "header": h.tostring()}

        # Read uncompressed/Rice MEFs sequentially into memory rather than
        # memory-mapping over a network filesystem, which stalls under
        # concurrent splitting. Stream-compressed FITS (.gz/.bz2) open directly.
        raw = (
            None
            if str(exp_path).endswith((".gz", ".bz2"))
            else Path(exp_path).read_bytes()
        )
        source = exp_path if raw is None else io.BytesIO(raw)
        chips = None
        headers = None
        with fits.open(source, memmap=False) as hdu_list:
            if len(hdu_list) != self._n_hdu + 1:
                raise ValueError(
                    f"Image {exp_path} has {len(hdu_list)} + 1 HDUs,"
                    + f" expected were {self._n_hdu} + 1"
                )

            if save_header and self._n_hdu == 40:
                # Only a whole MegaCam exposure shows the pattern its chips share.
                headers = [hdu.header for hdu in hdu_list[1:]]
                chips = [
                    _read_hdu_data(hdu_list[idx], idx)
                    for idx in range(1, self._n_hdu + 1)
                ]
            else:
                for idx in range(1, self._n_hdu + 1):
                    _write_ccd(
                        idx,
                        _read_hdu_data(hdu_list[idx], idx),
                        hdu_list[idx].header,
                    )

        del raw, source
        if chips is not None:
            peaks = subtract_pickup(chips)
            print(
                f"{exp_path}: readout pickup peaks at"
                + f" {peaks[0]:.1f} and {peaks[1]:.1f} sigma"
            )
            if self._correct_serial_cti:
                n_corr = correct_serial_cti(chips)
                print(
                    f"{exp_path}: serial CTI corrected on {n_corr} amplifiers"
                )
            for idx in range(1, self._n_hdu + 1):
                d = chips[idx - 1]
                chips[idx - 1] = None
                _write_ccd(idx, d, headers[idx - 1])

        if save_header:
            file_name = (
                f"{self._output_dir}/headers{self._file_number_string}.npy"
            )
            np.save(file_name, header_file)
