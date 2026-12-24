"""SETOOLS.

This module contains a class to handle operations on SExtractor output
catalogues.

:Authors: Axel Guinot

"""

import operator
import os
import re
import string

import matplotlib
matplotlib.use('Agg')

import matplotlib.pylab as plt
import numpy as np

from shapepipe.pipeline import file_io
from shapepipe.pipeline.str_handler import StrInterpreter
from shapepipe.utilities.file_system import mkdir


SKY_SPLIT_CELL_ARCSEC = 10.0

_SKY_COORD_PAIRS = (
    ("XWIN_WORLD", "YWIN_WORLD"),
    ("ALPHA_J2000", "DELTA_J2000"),
    ("X_WORLD", "Y_WORLD"),
)

_BALANCED_2X2 = np.array(
    [
        [0, 0, 1, 1],
        [0, 1, 0, 1],
        [0, 1, 1, 0],
        [1, 0, 0, 1],
        [1, 0, 1, 0],
        [1, 1, 0, 0],
    ],
    dtype=np.int8,
)


def _sky_half_split(ra, dec, cell_arcsec=SKY_SPLIT_CELL_ARCSEC):
    """Split stars into two disjoint halves deterministically by sky position.

    Assigns each star from its sky coordinate ``(ra, dec)`` alone (degrees),
    with no dependence on exposure ID, CCD, catalogue order, or neighbouring
    stars, so the same physical star on the sky lands in the same half across
    every overlapping exposure.

    The sky is tiled into equal-width declination rings of height
    ``cell_arcsec`` grouped into ``2x2`` blocks with an even number of
    ``cos(dec)``-scaled RA cells per block. Each ``2x2`` block is hashed with
    SplitMix64 to one of the six balanced 2-of-4 patterns, giving exact local
    50/50 area balance without periodic checkerboard correlation.
    """
    ra_arr = np.asarray(ra, dtype=np.float64)
    dec_arr = np.asarray(dec, dtype=np.float64)
    if len(ra_arr) == 0:
        empty = np.empty(0, dtype=int)
        return empty, empty

    cell_deg = float(cell_arcsec) / 3600.0
    n_dec = max(2, 2 * int(round(90.0 / cell_deg)))
    dec_clip = np.clip(dec_arr, -90.0, 90.0)
    iy = np.clip(np.floor((dec_clip + 90.0) / cell_deg).astype(np.int64), 0, n_dec - 1)
    by = iy // 2

    dec_block = np.clip((2 * by + 1.0) * cell_deg - 90.0, -89.999, 89.999)
    n_ra = np.maximum(
        2,
        2 * np.rint(180.0 * np.cos(np.deg2rad(dec_block)) / cell_deg).astype(np.int64),
    )
    ra_wrap = np.mod(ra_arr, 360.0)
    ix = np.floor(ra_wrap * (n_ra / 360.0)).astype(np.int64) % n_ra
    bx = ix // 2
    loc = (iy & 1) * 2 + (ix & 1)

    with np.errstate(over="ignore"):
        h = (bx.astype(np.uint64) * np.uint64(0x9E3779B97F4A7C15)) ^ (
            by.astype(np.uint64) * np.uint64(0xBF58476D1CE4E5B9)
        )
        h ^= h >> np.uint64(30)
        h *= np.uint64(0xBF58476D1CE4E5B9)
        h ^= h >> np.uint64(27)
        h *= np.uint64(0x94D049BB133111EB)
        h ^= h >> np.uint64(31)

    half_bit = _BALANCED_2X2[(h % np.uint64(6)).astype(np.int64), loc]
    return np.flatnonzero(half_bit == 0), np.flatnonzero(half_bit == 1)


def _stratified_half_split(x, y, seed):
    """Split ``N`` 2D points into two disjoint, spatially-stratified halves.

    Recursively bisects along the wider coordinate span with an even left
    partition so every leaf has size 2 (plus at most one unpaired point when
    ``N`` is odd). Each pair is assigned randomly to ``(A, B)`` or ``(B, A)``
    with a deterministic ``RandomState(seed)``, giving ``|len(A) - len(B)| <= 1``,
    exact 50/50 marginal symmetry per star, and balanced spatial coverage across
    every region of the CCD.
    """
    n = len(x)
    if n == 0:
        empty = np.empty(0, dtype=int)
        return empty, empty
    rng = np.random.RandomState(seed)
    idx_a, idx_b = [], []

    def _split(indices):
        m = len(indices)
        if m == 1:
            if rng.randint(2) == 0:
                idx_a.append(int(indices[0]))
            else:
                idx_b.append(int(indices[0]))
            return
        if m == 2:
            if rng.randint(2) == 0:
                idx_a.append(int(indices[0]))
                idx_b.append(int(indices[1]))
            else:
                idx_b.append(int(indices[0]))
                idx_a.append(int(indices[1]))
            return
        coords = x[indices] if np.ptp(x[indices]) >= np.ptp(y[indices]) else y[indices]
        order = np.argsort(coords, kind="mergesort")
        ordered = indices[order]
        # Keep the left child even so all leaves have size 2 except at most one
        # singleton across the entire CCD when N is odd.
        left_n = 2 if m == 3 else (m // 2) & ~1
        _split(ordered[:left_n])
        _split(ordered[left_n:])

    _split(np.arange(n, dtype=int))
    return np.sort(np.asarray(idx_a, dtype=int)), np.sort(np.asarray(idx_b, dtype=int))


class SETools(object):
    """The SETools Class.

    Tools to analyse SExtractor catalogues.

    Parameters
    ----------
    cat: str, numpy.ndarray
        Path to SExtractor catalogue (FITS_LDAC format) or numpy.ndarray
        (structured array)
    output_dir: str
        Path to pipeline result directory
    file_number_string: str
        input catalogue number/specifier
    config_filepath: str
        Path to ``config.setools`` file
    cat_file: bool, optional
        ``True`` if ``cat`` is a path to a file, ``False`` otherwise

    """

    def __init__(
        self,
        cat,
        output_dir,
        file_number_string,
        config_filepath,
        cat_file=True,
    ):

        if cat_file:
            self._is_file = True
            self._cat_filepath = cat
            cat_file = file_io.FITSCatalogue(
                self._cat_filepath,
                SEx_catalogue=True,
            )
            cat_file.open()
            try:
                self._data = cat_file.get_data()
            except:
                raise IOError(f"Could not load catalogue data from {cat}")
            cat_file.close()

        else:
            self._cat_filepath = None
            self._is_file = False
            self._data = cat

        self._cat_size = len(self._data)
        self._config_file = open(config_filepath)
        self._output_dir = output_dir
        self._file_number_string = file_number_string

    def process(self, w_log):
        """Process.

        Main function called to process a SExtractor catalogue.

        Parameters
        ----------
        w_log : logging.Logger
            Logging instance

        """
        if self._is_file:
            file_number = self._file_number_string
        else:
            file_number = ""

        self.read()

        # Processing: Create mask = filter input
        if len(self._mask) != 0:
            direc = f"{self._output_dir}/mask"
            mkdir(direc)
            self._make_mask()
            for key in self.mask.keys():
                if "NO_SAVE" in self._mask[key]:
                    continue
                file_name = f"{direc}/{key}{file_number}.fits"
                self.save_mask(self.mask[key], file_name)

        if len(self._plot) != 0:
            direc = f"{self._output_dir}/plot"
            mkdir(direc)
            self._make_plot()
            for key in self.plot.keys():
                output_path = f"{direc}/{key}{file_number}"
                SEPlot(self.plot[key], self._data, output_path, self.mask)

        if len(self._new_cat) != 0:
            direc = f"{self._output_dir}/new_cat"
            mkdir(direc)
            self._make_new_cat()
            for key in self.new_cat.keys():
                file_name = f"{direc}/{key}{file_number}"
                self.save_new_cat(self.new_cat[key], file_name)

        if len(self._rand_split) != 0:
            direc = f"{self._output_dir}/rand_split"
            mkdir(direc)
            self._make_rand_split()

            for sample_type in self.rand_split.keys():
                empty_found = False
                for ratio in self.rand_split[sample_type].keys():
                    if (
                        not empty_found
                        and ratio != "ratio_0"
                        and len(self.rand_split[sample_type][ratio]) == 0
                    ):
                        empty_found = True
                if empty_found:
                    w_log.info(
                        "At least one random-split catalogue is empty, no "
                        + "random sub-samples written for sample_type="
                        + f"{sample_type}"
                    )
                    continue

                output_dir = f"{direc}/{sample_type}_"
                self.save_rand_split(
                    self.rand_split[sample_type],
                    output_dir,
                    file_number,
                )

        if len(self._stat) != 0:
            direc = f"{self._output_dir}/stat"
            mkdir(direc)
            self._make_stat()
            for key in self.stat.keys():
                output_path = f"{direc}/{key}{file_number}.txt"
                self.save_stat(self.stat[key], output_path)

    def read(self):
        """Read the Configuration File.

        This function read the config file and creates a dictionary for every
        task.

        Raises
        ------
        RuntimeError
            If not section found
        ValueError
            For invalid section

        """
        self._config_file.seek(0)

        self._mask = {}
        self._mask_key = []
        self._plot = {}
        self._stat = {}
        self._new_cat = {}
        self._rand_split = {}
        in_section = 0
        while True:
            line_tmp = self._config_file.readline()

            if line_tmp == "":
                break

            line_tmp = self._clean_line(line_tmp)

            if line_tmp is None:
                continue

            # Loop over SETools file, look for section headers
            # [SECTION_TYPE:OBJECT_NAME], e.g.
            # [MASK:star_selection]

            if (in_section != 0) & (re.split(r"\[", line_tmp)[0] == ""):
                in_section = 0
            if not in_section:
                if re.split(r"\[", line_tmp)[0] != "":
                    raise RuntimeError("No section found")

                sec = re.split(r"\[|\]", line_tmp)[1]
                if re.split(":", sec)[0] == "MASK":
                    in_section = 1
                    try:
                        mask_name = re.split(":", sec)[1]
                    except Exception:
                        mask_name = f"mask_{len(self._mask) + 1}"
                    self._mask_key.append(mask_name)
                    self._mask[mask_name] = []
                elif re.split(":", sec)[0] == "PLOT":
                    in_section = 2
                    try:
                        plot_name = re.split(":", sec)[1]
                    except Exception:
                        plot_name = f"plot_{len(self._plot) + 1}"
                    self._plot[plot_name] = []
                elif re.split(":", sec)[0] == "STAT":
                    in_section = 3
                    try:
                        stat_name = re.split(":", sec)[1]
                    except Exception:
                        stat_name = f"stat_{len(self._stat) + 1}"
                    self._stat[stat_name] = []
                elif re.split(":", sec)[0] == "NEW_CAT":
                    in_section = 4
                    try:
                        new_cat_name = re.split(":", sec)[1]
                    except Exception:
                        new_cat_name = f"new_cat_{len(self._new_cat) + 1}"
                    self._new_cat[new_cat_name] = []
                elif re.split(":", sec)[0] == "RAND_SPLIT":
                    in_section = 5
                    try:
                        rand_split_name = re.split(":", sec)[1]
                    except Exception:
                        rand_split_name = (
                            f"rand_split_{len(self._rand_split) + 1}"
                        )
                    self._rand_split[rand_split_name] = []
                else:
                    raise ValueError(
                        "Section has to be in ['MASK','PLOT','STAT',"
                        + "'NEW_CAT','RAND_SPLIT','FLAG_SPLIT']"
                    )
            else:
                if in_section == 1:
                    self._mask[mask_name].append(line_tmp)
                elif in_section == 2:
                    self._plot[plot_name].append(line_tmp)
                elif in_section == 3:
                    self._stat[stat_name].append(line_tmp)
                elif in_section == 4:
                    self._new_cat[new_cat_name].append(line_tmp)
                elif in_section == 5:
                    self._rand_split[rand_split_name].append(line_tmp)

    def _clean_line(self, line):
        """Clean Lines.

        This function is called during the reading process to clean lines
        from spaces, empty lines and ignore comments.

        Parameters
        ----------
        line : str
            Input line

        Returns
        -------
        str
            If the line is not empty or a comment return the contents and
            ``None`` otherwise

        """
        s = re.split('"', line)
        if len(s) == 3:
            line_tmp = s[0].replace(" ", "") + s[1] + s[2].replace(" ", "")
        else:
            line_tmp = line.replace(" ", "")

        if re.split("#", line_tmp)[0] == "":
            return None

        line_tmp = line_tmp.replace("\n", "")
        line_tmp = line_tmp.replace("\t", "")
        line_tmp = re.split("#", line_tmp)[0]

        if line_tmp != "":
            return line_tmp
        else:
            return None

    def save_mask(self, mask, output_path, ext_name="LDAC_OBJECTS"):
        """Save Mask.

        This function will apply a mask to the data and save them into a new
        SExtractor-like FITS file.

        Parameters
        ----------
        mask : numpy.ndarray
            Numpy array of boolean containing
        output_path : str
            Path to the general output directory
        ext_name : str, optional
            Name of the HDU containing masked data; default is ``LDAC_OBJECTS``
            SExtractor name

        Raises
        ------
        ValueError
            If mask not provided
        ValueError
            If output path not provided

        """
        if mask is None:
            raise ValueError("mask not provided")
        if len(mask) == 0:
            pass

        if output_path is None:
            raise ValueError("output path not provided")

        mask_file = file_io.FITSCatalogue(
            output_path,
            open_mode=file_io.BaseCatalogue.OpenMode.ReadWrite,
            SEx_catalogue=(self._cat_filepath is not None),
        )
        mask_file.save_as_fits(
            data=self._data[mask],
            ext_name=ext_name,
            sex_cat_path=self._cat_filepath,
        )

    def save_new_cat(self, new_cat, output_path, ext_name="LDAC_OBJECTS"):
        """Save New Catalogue.

        This function creates a new catalogue with a specific format
        (FITS bin table, SExtractor-like FITS catalogue or ASCII).

        Parameters
        ----------
        new_cat : dict
            Dictionary containing the data and ``OUTPUT_FORMAT``
        output_path : str
            Path of the output
        ext_name : str
            Name of the extension for FITS bin table output

        Raises
        ------
        ValueError
            If ``OUTPUT_FORMAT`` not provided
        ValueError
            For invalid output format

        """
        try:
            output_format = new_cat.pop("OUTPUT_FORMAT")
        except Exception:
            raise ValueError("OUTPUT_FORMAT not provided")

        if output_format == "fits":
            new_file = file_io.FITSCatalogue(
                output_path + ".fits",
                open_mode=file_io.BaseCatalogue.OpenMode.ReadWrite,
            )
            new_file.save_as_fits(data=new_cat, ext_name=ext_name)
        elif output_format == "SEx_cat":
            new_file = file_io.FITSCatalogue(
                output_path + ".fits",
                open_mode=file_io.BaseCatalogue.OpenMode.ReadWrite,
                SEx_catalogue=(self._cat_filepath is not None),
            )
            new_file.save_as_fits(
                data=new_cat,
                ext_name=ext_name,
                sex_cat_path=self._cat_filepath,
            )
        elif (output_format == "txt") | (output_format == "ascii"):
            new_file = open(output_path + ".txt", "w")
            new_file.write("# HEADER\n")
            new_file.write("# ")
            n_max = -1
            for key in new_cat.keys():
                if len(new_cat[key]) > n_max:
                    n_max = len(new_cat[key])
                new_file.write(f"{key}\t")
            new_file.write("\n")
            for idx in range(n_max):
                for key in new_cat.keys():
                    try:
                        new_file.write(f"{new_cat[key][idx]}\t")
                    except Exception:
                        new_file.write("\t")
                new_file.write("\n")
            new_file.close()
        else:
            raise ValueError("Format should be in ['fits', 'SEx_cat', 'txt']")

    def save_rand_split(
        self,
        rand_split,
        output_path,
        file_number,
        ext_name="LDAC_OBJECTS",
    ):
        """Save Random Split Catalogues.

        Save two catalogues following the random split specified.

        Parameters
        ----------
        rand_split : dict
            Dictionary containing the indices for the split and mask to apply
        output_path : str
            Path of the output dir
        file_number : str
            Numbering of the pipeline
        ext_name : str, optional
            Name of the extension where data are stored

        Raises
        ------
        ValueError
            If ``rand_split`` not provided
        ValueError
            If ``output_path`` not provided
        ValueError
            If ``file_number`` not provided

        """
        if rand_split is None:
            raise ValueError("rand_split not provided")
        if output_path is None:
            raise ValueError("output path not provided")
        if file_number is None:
            raise ValueError("file_number path not provided")

        mask = rand_split.pop("mask")
        veto_meta = getattr(self, "_rand_split_veto", {}).get(
            os.path.basename(output_path).removesuffix("_")
        )
        data = self._data[mask]

        for idx in rand_split.keys():
            rand_split_file = file_io.FITSCatalogue(
                f"{output_path}{idx}{file_number}.fits",
                open_mode=file_io.BaseCatalogue.OpenMode.ReadWrite,
                SEx_catalogue=(self._cat_filepath is not None),
            )
            sub = data[rand_split[idx]]
            if veto_meta is not None:
                from astropy.io import fits

                veto_col, veto_values = veto_meta
                veto_arr = veto_values[rand_split[idx]].astype(np.int16)
                if hasattr(sub, "columns") and sub.columns is not None:
                    cols = [
                        fits.Column(
                            name=c.name,
                            format=c.format,
                            unit=c.unit,
                            dim=c.dim,
                            array=np.asarray(sub[c.name]),
                        )
                        for c in sub.columns
                        if c.name != veto_col
                    ]
                    cols.append(
                        fits.Column(name=veto_col, format="1I", array=veto_arr)
                    )
                    out_data = fits.BinTableHDU.from_columns(cols).data
                else:
                    out_dtype = [
                        d for d in sub.dtype.descr if d[0] != veto_col
                    ] + [(veto_col, "i2")]
                    out_data = np.empty(len(sub), dtype=out_dtype)
                    for name in sub.dtype.names:
                        if name != veto_col:
                            out_data[name] = sub[name]
                    out_data[veto_col] = veto_arr
                rand_split_file.save_as_fits(
                    data=out_data,
                    ext_name=ext_name,
                    sex_cat_path=self._cat_filepath,
                )
            else:
                rand_split_file.save_as_fits(
                    data=sub,
                    ext_name=ext_name,
                    sex_cat_path=self._cat_filepath,
                )

    def save_stat(self, stat, output_path):
        """Save Statistics.

        Save the statistics in ASCII format.

        Parameters
        ----------
        stat : dict
            Dictionary containing the statistics
        output_path : str
            Path of the output dir

        Raises
        ------
        ValueError
            If ``stat`` not provided
        ValueError
            If ``output`` path not provided

        """
        if stat is None:
            raise ValueError("stat not provided")
        if output_path is None:
            raise ValueError("output path not provided")

        file = open(output_path, "w")
        file.write("# Statistics\n")

        for key in stat.keys():
            file.write(f"{key} = {str(stat[key])}\n")

        file.close()

    def _make_mask(self):
        """Make Mask.

        This function transforms the constraints from the config file to
        conditions.

        Raises
        ------
        RuntimeError
            If value not found in mask

        """
        if len(self._mask) == 0:
            return None

        self.mask = {}

        for key in self._mask_key:
            global_mask = np.ones(self._cat_size, dtype=bool)
            global_ind = np.where(global_mask)[0]
            for idx in self._mask[key]:
                s = re.split("{|}", idx)
                if s[0] == "":
                    try:
                        global_mask &= self.mask[s[1]]
                        global_ind = np.where(global_mask)[0]
                        self._mask[key].pop(self._mask[key].index(idx))
                    except Exception:
                        raise RuntimeError(f'"{s[1]}" not found in mask')

            mask_tmp = None
            for idx in self._mask[key]:
                if idx == "NO_SAVE":
                    continue
                tmp = StrInterpreter(
                    idx,
                    self._data[global_mask],
                    make_compare=True,
                    mask_dict=self.mask,
                ).result
                if mask_tmp is None:
                    mask_tmp = np.ones(tmp.shape[0], dtype=bool)
                mask_tmp &= tmp

            new_ind = global_ind[mask_tmp]
            final_mask = np.zeros(self._cat_size, dtype=bool)
            final_mask[new_ind] = True

            self.mask[key] = final_mask

    def _make_plot(self):
        """Make Plot.

        This function interpret the different parameters for the plot.

        Raises
        ------
        ValueError
            If plot option keyword or value is not in the correct format
        ValueError
            If plot keyword not in the correct format

        """
        if len(self._plot) == 0:
            return None

        self.plot = {}
        for key in self._plot.keys():
            self.plot[key] = {}
            for idx in self._plot[key]:
                s = re.split("=", idx)
                if len(s) != 2:
                    raise ValueError(
                        "Plot option keyword/value not in correct format "
                        + f"(key=val): {idx}"
                    )
                ss = re.split("_", s[0])
                if len(ss) == 1:
                    self.plot[key][ss[0]] = {"0": s[1]}
                elif len(ss) == 2:
                    if ss[0] not in self.plot[key].keys():
                        self.plot[key][ss[0]] = {}
                    self.plot[key][ss[0]][ss[1]] = s[1]
                else:
                    raise ValueError(
                        "Plot keyword not in correct format (key or key_i)"
                        + f": {idx}"
                    )

    def _make_new_cat(self):
        """Make New Catalogue.

        This function interprets the contents for each column of the new
        catalogue.

        Raises
        ------
        ValueError
            For invalid output format

        """
        if len(self._new_cat) == 0:
            return None

        self.new_cat = {}
        for key in self._new_cat.keys():
            self.new_cat[key] = {}
            for idx in self._new_cat[key]:
                s = re.split("=", idx)
                if len(s) == 2:
                    if s[0] == "OUTPUT_FORMAT":
                        self.new_cat[key][s[0]] = s[1]
                    else:
                        self.new_cat[key][s[0]] = StrInterpreter(
                            s[1],
                            self._data,
                            make_compare=False,
                            mask_dict=self.mask,
                        ).result
                else:
                    raise ValueError(f"Not a valid format : {idx}")

    def _veto_values(self, names, selected):
        """Number of the first mask in ``names`` that holds each selected object, else 0."""
        return np.select(
            [np.asarray(self.mask[k][selected], dtype=bool) for k in names],
            range(1, len(names) + 1),
        ).astype(np.int16)

    def _make_rand_split(self):
        """Make Random Split.

        This function creates mask with random indices corresponding to the
        specfied ratio.

        @sc [decision:star_selection_psf.psf_train_validation_split,label:reproducibility] split-seeded-by-file-number
        The permutation is seeded from the digits of the unit's file number, so
        a CCD gets the same PSF training and validation stars on every run;
        never draw from a global or unseeded generator here. The
        ``ratio_<RATIO>`` subset (20 % under RATIO = 20) is the validation
        sample and its complement trains PSFEx (``star_split_ratio_80``);
        swapping them starves the model of stars below the acceptance gate.

        ``TRAIN_VETO`` names masks of stars that must not train the PSF.
        ``VETO_COL`` says which one a star is in first, counted from 1 (0: in
        none). Vetoed stars leave the catalogues, except those drawn for
        validation; ``KEEP_VETOED = True`` puts all of them in the validation
        file, where ``VETO_COL`` tells them from the stars held out as a test.

        Raises
        ------
        ValueError
            For invalid random split format
        ValueError
            If ratio is not a number
        ValueError
            If mask does not exist

        """
        if len(self._rand_split) == 0:
            return None

        self.rand_split = {}
        self._rand_split_veto = {}
        mask = np.ones(self._cat_size, dtype=bool)
        for key in self._rand_split.keys():
            self.rand_split[key] = {}
            veto_mask_name = None
            veto_col = "GAIA_BINARY"
            keep_vetoed = False
            max_train = 0
            for idx in self._rand_split[key]:
                s = re.split("=", idx)
                if len(s) != 2:
                    raise ValueError(
                        f"Not a valid format : {self._rand_split[key][0]}"
                    )
                if s[0] == "RATIO":
                    try:
                        ratio = float(s[1])
                    except Exception:
                        raise ValueError("RATIO is not a number")
                    if ratio >= 1:
                        ratio /= 100.0
                elif s[0] == "MAX_TRAIN":
                    try:
                        max_train = int(s[1])
                    except Exception:
                        raise ValueError("MAX_TRAIN is not an integer")
                elif s[0] == "MASK":
                    ss = re.split(",", s[1])
                    for k in ss:
                        try:
                            mask &= self.mask[k]
                        except Exception:
                            raise ValueError(f"mask {k} does not exist")
                elif s[0] == "TRAIN_VETO":
                    veto_mask_name = [k.strip() for k in s[1].split(",")]
                    for k in veto_mask_name:
                        if k not in self.mask:
                            raise ValueError(f"mask {k} does not exist")
                elif s[0] == "KEEP_VETOED":
                    keep_vetoed = s[1].strip().lower() == "true"
                elif s[0] == "VETO_COL":
                    veto_col = s[1].strip()

            cat_size = len(np.where(mask)[0])
            n_keep = int(np.ceil(cat_size * ratio))
            # See the split-seeded-by-file-number contract above.
            seed = int(
                re.sub(r"\D", "", self._file_number_string) or 0
            ) % (2 ** 32)
            split_half = os.environ.get("SP_STAR_SPLIT_HALF", "").strip().upper()
            if split_half == "FULL":
                split_half = ""
            if split_half:
                if split_half not in ("A", "B"):
                    raise ValueError(
                        f"Unsupported SP_STAR_SPLIT_HALF={split_half!r}; "
                        "expected '', 'full', 'A', or 'B'"
                    )
                split_mode = os.environ.get("SP_STAR_SPLIT_MODE", "sky").strip().lower()
                if split_mode == "sky":
                    names = self._data.dtype.names
                    sky_pair = next(
                        (p for p in _SKY_COORD_PAIRS if p[0] in names and p[1] in names),
                        None,
                    )
                    if sky_pair is None:
                        raise ValueError(
                            "SP_STAR_SPLIT_MODE=sky needs sky coordinates, one of "
                            f"{_SKY_COORD_PAIRS}"
                        )
                    ra_sel = np.asarray(self._data[sky_pair[0]][mask], dtype=float)
                    dec_sel = np.asarray(self._data[sky_pair[1]][mask], dtype=float)
                    # Catalogues whose sky coordinates are placeholders (all
                    # equal, or not finite) have no sky position to split by.
                    placeholder = len(ra_sel) > 1 and (
                        not (np.isfinite(ra_sel).all() and np.isfinite(dec_sel).all())
                        or (np.ptp(ra_sel) == 0.0 and np.ptp(dec_sel) == 0.0)
                    )
                    split_mode = "exposure" if placeholder else "sky"
                if split_mode == "sky":
                    idx_a, idx_b = _sky_half_split(ra_sel, dec_sel)
                elif split_mode == "exposure":
                    x_sel = np.asarray(self._data["XWIN_IMAGE"][mask], dtype=float)
                    y_sel = np.asarray(self._data["YWIN_IMAGE"][mask], dtype=float)
                    idx_a, idx_b = _stratified_half_split(x_sel, y_sel, seed)
                else:
                    raise ValueError(
                        f"Unsupported SP_STAR_SPLIT_MODE={split_mode!r}; "
                        "expected 'sky' or 'exposure'"
                    )
                if split_half == "A":
                    mask_left, mask_ratio = idx_a, idx_b
                else:
                    mask_left, mask_ratio = idx_b, idx_a
                if veto_mask_name is not None:
                    veto = self._veto_values(veto_mask_name, mask)
                    self._rand_split_veto[key] = (veto_col, veto)
                    if keep_vetoed:
                        mask_ratio = np.append(mask_ratio, mask_left[veto[mask_left] > 0])
                    mask_left = mask_left[veto[mask_left] == 0]
                mask_dropped = np.array([], dtype=int)
                if max_train > 0 and len(mask_left) > max_train:
                    perm_cap = np.random.RandomState(seed).permutation(len(mask_left))
                    mask_dropped = np.sort(mask_left[perm_cap[max_train:]])
                    mask_left = np.sort(mask_left[perm_cap[:max_train]])
            else:
                perm = np.random.RandomState(seed).permutation(cat_size)
                mask_ratio = perm[:n_keep]
                rest = perm[n_keep:]
                if veto_mask_name is not None:
                    veto = self._veto_values(veto_mask_name, mask)
                    self._rand_split_veto[key] = (veto_col, veto)
                    if keep_vetoed:
                        mask_ratio = np.append(mask_ratio, rest[veto[rest] > 0])
                    rest = rest[veto[rest] == 0]
                if max_train > 0 and len(rest) > max_train:
                    mask_left = np.sort(rest[:max_train])
                    mask_dropped = np.sort(rest[max_train:])
                else:
                    mask_left = np.sort(rest)
                    mask_dropped = np.array([], dtype=int)
            self.rand_split[key]["mask"] = mask
            self.rand_split[key][f"ratio_{int(ratio * 100)}"] = mask_ratio
            self.rand_split[key][f"ratio_{100 - int(ratio * 100)}"] = mask_left
            if len(mask_dropped) > 0:
                self.rand_split[key]["dropped"] = mask_dropped

    def _make_stat(self):
        """Make Statistics.

        This function interprets the different statistics required.

        Raises
        ------
        ValueError
            For invalid statistics format

        """
        if len(self._stat) == 0:
            return None

        self.stat = {}
        for key in self._stat.keys():
            self.stat[key] = {}
            for idx in self._stat[key]:
                s = re.split("=", idx)
                if len(s) != 2:
                    raise ValueError(f"Not a valid format : {idx}")
                self.stat[key][s[0]] = StrInterpreter(
                    s[1],
                    self._data,
                    make_compare=False,
                    mask_dict=self.mask,
                ).result


class SEPlot(object):
    """The SEPlot Class.

    Tools to create plots.

    Parameters
    ----------
    plot_dict : dict
        Dictionary containing the parameters for the plot
    catalogue : numpy.recarray or astropy.fits.fitsrec
        Array containing the full data
    output_path : str
        Path for the output
    mask_dict : dict, optional
        Dictionary containing masks to apply

    Raises
    ------
    ValueError
        If ``plot_dict`` not provided
    ValueError
        If ``catalogue`` not provided
    ValueError
        If ``output_path`` not provided
    ValueError
        If plot type not specified
    ValueError
        For invalid plot type

    Notes
    -----
    Types of plots available : plot, scatter, hist.

    """

    def __init__(self, plot_dict, catalogue, output_path, mask_dict=None):

        if plot_dict is None:
            raise ValueError("plot_dict not provided")
        if catalogue is None:
            raise ValueError("catalogue not provided")
        if output_path is None:
            raise ValueError("output_path not provided")

        self._plot = plot_dict
        self._output_path = output_path
        self._cat = catalogue
        self._mask_dict = mask_dict

        if "TYPE" not in self._plot.keys():
            raise ValueError("Plot type not specified")

        if self._plot["TYPE"]["0"] in ["plot", "PLOT"]:
            self._check_key_for_plot(["X", "Y"])
            self._make_plot()
        elif self._plot["TYPE"]["0"] in ["scatter", "SCATTER"]:
            self._check_key_for_plot(["X", "Y"])
            self._make_scatter()
        elif self._plot["TYPE"]["0"] in [
            "histogram",
            "hist",
            "HISTOGRAM",
            "HIST",
        ]:
            self._check_key_for_plot(["Y"])
            self._make_hist()
        else:
            raise ValueError(f'Type : {self._plot["TYPE"]["0"]} not available')

    def _check_key_for_plot(self, key_list):
        """Check Key for Plot.

        Raise exception if keys not found in plot description.

        Parameters
        ----------
        key_list: list
            List of keys

        Raises
        ------
        ValueError
            If key not provided for plot type

        """
        for key in key_list:
            if key not in self._plot.keys():
                raise ValueError(
                    f"Key '{key}' not provided for plot of type "
                    + f'\'{self._plot["TYPE"]["0"]}\''
                )

    def _make_plot(self):
        """Make Plot.

        This function calls ``matplotlib.pyplot.plot``.

        Raises
        ------
        ValueError
            If X not provided for each value of Y
        ValueError
            If plot keyword not in the correct format

        See Also
        --------
        matplotlib.pyplot.plot

        """
        self._fig = plt.figure()

        if "TITLE" in self._plot.keys():
            title = self._plot["TITLE"]["0"]
            s = re.split("@", title)
            if len(s) >= 3:
                title = s[0]
                ii = 1
                for idx in s[1:-1]:
                    if ii % 2 == 0:
                        title += idx
                    else:
                        title += str(
                            StrInterpreter(
                                idx,
                                self._cat,
                                make_compare=False,
                                mask_dict=self._mask_dict,
                            ).result
                        )
                    ii += 1
        else:
            title = ""

        self._fig.suptitle(title)

        for key in self._plot["Y"].keys():
            if "LABEL" in self._plot.keys():
                try:
                    label = self._plot["LABEL"][key]
                    s = re.split("@", label)
                    if len(s) >= 3:
                        label = s[0]
                        jj = 1
                        for j in s[1:-1]:
                            if jj % 2 == 0:
                                label += j
                            else:
                                label += str(
                                    StrInterpreter(
                                        j,
                                        self._cat,
                                        make_compare=False,
                                        mask_dict=self._mask_dict,
                                    ).result
                                )
                            jj += 1
                except Exception:
                    label = None
            else:
                label = None
            if "COLOR" in self._plot.keys():
                try:
                    color = self._plot["COLOR"][key]
                except Exception:
                    color = None
            else:
                color = None
            if "MARKER" in self._plot.keys():
                try:
                    marker = self._plot["MARKER"][key]
                except Exception:
                    marker = "+"
            else:
                marker = "+"
            if "MARKERSIZE" in self._plot.keys():
                try:
                    markersize = self._plot["MARKERSIZE"][key]
                except Exception:
                    markersize = 1
            else:
                markersize = 1
            if "LINE" in self._plot.keys():
                try:
                    line = self._plot["LINE"][key]
                except Exception:
                    line = ""
            else:
                line = ""
            if "ALPHA" in self._plot.keys():
                try:
                    alpha = self._plot["ALPHA"][key]
                except Exception:
                    alpha = None
            else:
                alpha = None

            try:
                x = self._plot["X"][key]
            except Exception:
                if len(self._plot["X"]) == 1:
                    x = self._plot["X"][self._plot["X"].keys()[0]]
                else:
                    raise ValueError(
                        "You need to specify X for each Y provided if they "
                        + "dont have the same"
                    )

            plt.plot(
                StrInterpreter(x, self._cat, mask_dict=self._mask_dict).result,
                StrInterpreter(
                    self._plot["Y"][key],
                    self._cat,
                    mask_dict=self._mask_dict,
                ).result,
                label=label,
                color=color,
                marker=marker,
                markersize=markersize,
                ls=line,
                alpha=alpha,
                figure=self._fig,
            )

        # Set ploy limits for x and y
        for lim, set_lim in zip(["XLIM", "YLIM"], [plt.xlim, plt.ylim]):
            if lim in self._plot.keys():
                try:
                    val = re.split(",", self._plot[lim]["0"])
                except Exception:
                    raise ValueError(
                        f"Plot {lim} keyword/value not in correct format "
                        + f'({lim}=lower,upper): {self._plot[lim]["0"]}'
                    )

                set_lim(float(val[0]), float(val[1]))

        if "LABEL" in self._plot.keys():
            plt.legend()

        if "XLABEL" in self._plot.keys():
            plt.xlabel(self._plot["XLABEL"]["0"])
        if "YLABEL" in self._plot.keys():
            plt.ylabel(self._plot["YLABEL"]["0"])

        if "FORMAT" in self._plot.keys():
            out_format = self._plot["FORMAT"]["0"]
        else:
            out_format = "PNG"

        self._fig.savefig(
            f"{self._output_path}.{out_format.lower()}",
            format=out_format,
        )
        plt.close()

    def _make_scatter(self):
        """Make Scatter.

        This function calls ``matplotlib.pyplot.scatter``.

        Raises
        ------
        ValueError
            If X not provided for every ``SCATTER``
        ValueError
            If Y not provided for every ``SCATTER``

        See Also
        --------
        matplotlib.pyplot.scatter

        """
        self._fig = plt.figure()

        if "TITLE" in self._plot.keys():
            title = self._plot["TITLE"]["0"]
            s = re.split("@", title)
            if len(s) >= 3:
                title = s[0]
                counter = 1
                for idx in s[1:-1]:
                    if counter % 2 == 0:
                        title += idx
                    else:
                        title += str(
                            StrInterpreter(
                                idx,
                                self._cat,
                                make_compare=False,
                                mask_dict=self._mask_dict,
                            ).result
                        )
                    counter += 1
        else:
            title = ""

        self._fig.suptitle(title)

        for key in self._plot["SCATTER"].keys():
            if "LABEL" in self._plot.keys():
                try:
                    label = self._plot["LABEL"][key]
                    s = re.split("@", label)
                    if len(s) >= 3:
                        label = s[0]
                        jj = 1
                        for j in s[1:-1]:
                            if jj % 2 == 0:
                                label += j
                            else:
                                label += str(
                                    StrInterpreter(
                                        j,
                                        self._cat,
                                        make_compare=False,
                                        mask_dict=self._mask_dict,
                                    ).result
                                )
                            jj += 1
                except Exception:
                    label = None
            else:
                label = None
            if "MARKER" in self._plot.keys():
                try:
                    marker = self._plot["MARKER"][key]
                except Exception:
                    marker = "+"
            else:
                marker = "+"
            if "ALPHA" in self._plot.keys():
                try:
                    alpha = self._plot["ALPHA"][key]
                except Exception:
                    alpha = None
            else:
                alpha = None

            try:
                x = self._plot["X"][key]
            except Exception:
                if len(self._plot["X"]) == 1:
                    x = self._plot["X"][self._plot["X"].keys()[0]]
                else:
                    raise ValueError(
                        "You need to specify X for each SCATTER provided if "
                        + "they dont have the same"
                    )
            try:
                y = self._plot["Y"][key]
            except Exception:
                if len(self._plot["Y"]) == 1:
                    y = self._plot["Y"][self._plot["Y"].keys()[0]]
                else:
                    raise ValueError(
                        "You need to specify Y for each SCATTER provided if "
                        + "they dont have the same"
                    )

            plt.scatter(
                StrInterpreter(x, self._cat, mask_dict=self._mask_dict).result,
                StrInterpreter(y, self._cat, mask_dict=self._mask_dict).result,
                c=StrInterpreter(
                    self._plot["SCATTER"][key],
                    self._cat,
                    mask_dict=self._mask_dict,
                ).result,
                label=label,
                marker=marker,
                alpha=alpha,
                figure=self._fig,
            )

        if "LABEL" in self._plot.keys():
            plt.legend()
        if "XLABEL" in self._plot.keys():
            plt.xlabel(self._plot["XLABEL"]["0"])
        if "YLABEL" in self._plot.keys():
            plt.ylabel(self._plot["YLABEL"]["0"])

        plt.colorbar()

        if "FORMAT" in self._plot.keys():
            out_format = self._plot["FORMAT"]["0"]
        else:
            out_format = "PNG"

        self._fig.savefig(
            f"{self._output_path}.{out_format.lower()}",
            format=out_format,
        )
        plt.close()

    def _make_hist(self):
        """Make Hist.

        This function calls ``matplotlib.pyplot.hist``.

        See Also
        --------
        matplotlib.pyplot.hist

        """
        self._fig = plt.figure()

        if "TITLE" in self._plot.keys():
            title = self._plot["TITLE"]["0"]
            s = re.split("@", title)
            if len(s) >= 3:
                title = s[0]
                counter = 1
                for idx in s[1:-1]:
                    if counter % 2 == 0:
                        title += idx
                    else:
                        title += str(
                            StrInterpreter(
                                idx,
                                self._cat,
                                make_compare=False,
                                mask_dict=self._mask_dict,
                            ).result
                        )
                    counter += 1
        else:
            title = ""

        self._fig.suptitle(title)

        if "HTYPE" in self._plot.keys():
            htype = self._plot["HTYPE"]["0"]
        else:
            htype = "bar"
        if "LOG" in self._plot.keys():
            if self._plot["LOG"]["0"] in ["True", "true", "1"]:
                log = True
            else:
                log = False
        else:
            log = False

        for key in self._plot["Y"].keys():
            if "LABEL" in self._plot.keys():
                try:
                    label = self._plot["LABEL"][key]
                    s = re.split("@", label)
                    if len(s) >= 3:
                        label = s[0]
                        jj = 1
                        for j in s[1:-1]:
                            if jj % 2 == 0:
                                label += j
                            else:
                                label += str(
                                    StrInterpreter(
                                        j,
                                        self._cat,
                                        make_compare=False,
                                        mask_dict=self._mask_dict,
                                    ).result
                                )
                            jj += 1
                except Exception:
                    label = None
            else:
                label = None
            if "COLOR" in self._plot.keys():
                try:
                    color = self._plot["COLOR"][key]
                except Exception:
                    color = None
            else:
                color = None
            if "BIN" in self._plot.keys():
                try:
                    bins = int(self._plot["BIN"][key])
                except Exception:
                    if len(self._plot["BIN"]) == 1:
                        bins = int(
                            self._plot["BIN"][self._plot["BIN"].keys()[0]]
                        )
            else:
                bins = 50
            if "ALPHA" in self._plot.keys():
                try:
                    alpha = float(self._plot["ALPHA"][key])
                except Exception:
                    alpha = None
            else:
                alpha = None

            plt.hist(
                StrInterpreter(
                    self._plot["Y"][key],
                    self._cat,
                    mask_dict=self._mask_dict,
                ).result,
                bins=bins,
                color=color,
                label=label,
                alpha=alpha,
                histtype=htype,
                log=log,
            )

        if "LABEL" in self._plot.keys():
            plt.legend()
        if "XLABEL" in self._plot.keys():
            plt.xlabel(self._plot["XLABEL"]["0"])
        if "YLABEL" in self._plot.keys():
            plt.ylabel(self._plot["YLABEL"]["0"])
        if "FORMAT" in self._plot.keys():
            out_format = self._plot["FORMAT"]["0"]
        else:
            out_format = "PNG"

        self._fig.savefig(
            f"{self._output_path}.{out_format.lower()}",
            format=out_format,
        )
        plt.close()
