"""PSFEX SCRIPT.

This module contains a wrapper class to prepare the PSFEx command line.

:Author: Axel Guinot

"""

import os
import re

from astropy.io import fits


class PSFExCaller:
    """The PSFEx Caller.

    This class contains method to generate a PSFex command line.

    Parameters
    ----------
    psfex_executable_path: str
        Full path to the PSFEx executable
    input_file_path: str
        Full path of the input file
    psfex_config_file: str
        Full path of the PSFEx configuration file (``.psfex``)
    output_dir: str
        Full path of the output directory
    outcatalog_name: str
        Full path pf the output catalogue
    check_image_list: list
        List of check images
    file_number_string: str, optional
        File number suffix for check-image naming, default is ``""``

    """

    def __init__(
        self,
        psfex_executable_path,
        input_file_path,
        psfex_config_file,
        output_dir,
        outcatalog_name,
        check_image_list,
        file_number_string="",
    ):
        self.psfex_executable_path = psfex_executable_path
        self.input_file_path = input_file_path
        self.psfex_config_file = psfex_config_file
        self.output_dir = output_dir
        self.outcatalog_name = outcatalog_name
        self.check_image_list = check_image_list
        self.file_number_string = file_number_string

    def generate_command(self):
        """Generate Command.

        This method generates a command line for running PSFEx.

        Returns
        -------
        str
            Command line with correct and complete paths for PSFEx execution

        """
        # Prepare command line
        command_line = (
            f"{self.psfex_executable_path} "
            + f"{self.input_file_path} "
            + f"-c {self.psfex_config_file} "
            + f"-PSF_DIR {self.output_dir} "
            + f"-OUTCAT_NAME {self.outcatalog_name}"
        )

        if (len(self.check_image_list) == 1) & (self.check_image_list[0] == ""):
            check_type_list = ["NONE"]
            check_name_list = ["none"]
        else:
            # Get pattern for filenaming from file in list
            input_file_name = os.path.split(self.input_file_path)[-1]
            input_file_noext = os.path.splitext(input_file_name)[0]
            if self.file_number_string:
                suffix = re.split(
                    re.escape(self.file_number_string), input_file_noext
                )[0]
            else:
                suffix = f"{input_file_noext}_"

            check_type_list = []
            check_name_list = []
            for check_image in self.check_image_list:
                check_type_list.append(check_image.upper())
                check_name_list.append(
                    f"{self.output_dir}"
                    + f"/{suffix}"
                    + f"{check_image.lower()}"
                    + f"{self.file_number_string}.fits"
                )

        # Add checks to command line
        command_line += (
            f' -CHECKIMAGE_TYPE {",".join(check_type_list)}'
            + f' -CHECKIMAGE_NAME {",".join(check_name_list)}'
        )

        self.command_line = command_line
        return command_line

    @staticmethod
    def parse_errors(stderr, stdout):
        """Parse Errors.

        This methoid moves errors from the standard output of PSFEx to the
        standard error.

        Parameters
        ----------
        stderr: str
            String containing the standard error contents
        stdout: str
            String containing the standard output content

        Returns
        -------
        tuple
            Updated standard output and error

        """
        check_error = re.findall("error", stdout.lower())
        check_error2 = re.findall("all done", stdout.lower())

        if check_error == []:
            stderr2 = ""
        else:
            stderr2 = stdout

        if check_error2 == []:
            stderr2 = stdout

        return stdout, stderr2


def add_star_photometry(outcat_path, star_path):
    """Add Star Photometry.

    Append the input stars' ``SNR_WIN`` and ``MAG_AUTO`` to PSFEx's output
    catalogue, whose ``SOURCE_NUMBER`` is the star's 1-based row in the input.

    Parameters
    ----------
    outcat_path : str
        PSFEx output catalogue (FITS_LDAC), rewritten in place
    star_path : str
        The star catalogue PSFEx was run on

    """
    with (
        fits.open(outcat_path, memmap=False) as cat,
        fits.open(star_path, memmap=False) as star_cat,
    ):
        rows = cat["LDAC_OBJECTS"]
        stars = star_cat["LDAC_OBJECTS"].data[rows.data["SOURCE_NUMBER"] - 1]
        new = [
            fits.Column(name, "1E", array=stars[name])
            for name in ("SNR_WIN", "MAG_AUTO")
            if name in stars.names
        ]
        cat["LDAC_OBJECTS"] = fits.BinTableHDU.from_columns(
            rows.columns + fits.ColDefs(new), name="LDAC_OBJECTS"
        )
        cat.writeto(outcat_path, overwrite=True)
