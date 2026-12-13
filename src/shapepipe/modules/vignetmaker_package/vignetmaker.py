"""VIGNET MAKER.

This module contains a class to create postage stamps from images.

:Author: Axel Guinot

"""

import re
import os

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from sqlitedict import SqliteDict

from shapepipe.modules.sextractor_package.match_catalogue import relabel
from shapepipe.pipeline import file_io
from shapepipe.pipeline.stamp_store import save_stamp_store


def get_stamps(image, positions, rad):
    """Get Stamps.

    Extract postage stamps and record their sub-pixel centring.

    @sc [decision:preparation.stamp_positioning_and_padding]

    The image is zero-padded by ``rad`` on every side and a
    ``(2 * rad + 1, 2 * rad + 1)`` stamp is sliced around the integer pixel
    nearest each position (``numpy.round``). An out-of-bounds centre raises
    rather than wrapping modulo the image shape.

    Parameters
    ----------
    image : numpy.ndarray
        2D image array to extract from
    positions : numpy.ndarray
        ``(N, 2)`` array of 0-indexed ``[row, col]`` float positions
    rad : int
        Stamp radius; stamps are ``2 * rad + 1`` pixels on a side

    Returns
    -------
    stamps : numpy.ndarray
        ``(N, 2 * rad + 1, 2 * rad + 1)`` array of extracted stamps
    int_pos : numpy.ndarray
        ``(N, 2)`` integer array of the rounded ``[row, col]`` pixel each
        stamp is centred on
    offsets : numpy.ndarray
        ``(N, 2)`` float array of the sub-pixel ``[row, col]`` offset
        (``positions - int_pos``), in ``[-0.5, 0.5]``. This is the centroid
        prior consumed downstream by the ngmix ``"wcs"`` (coadd) centroid
        source, so the stamp and the prior share a single rounding and cannot
        disagree.

    Raises
    ------
    ValueError
        If ``positions`` is not ``(N, 2)`` or any stamp centre rounds to a
        pixel outside the image.

    """
    rad = int(rad)
    positions = np.asarray(positions, dtype=float)
    if positions.ndim != 2 or positions.shape[1] != 2:
        raise ValueError("positions must have shape (N, 2)")

    shape = np.array(image.shape)
    int_pos = np.round(positions).astype(int)
    offsets = positions - int_pos

    out_of_bounds = np.any((int_pos < 0) | (int_pos >= shape), axis=1)
    if np.any(out_of_bounds):
        raise ValueError(
            f"Stamp centre(s) fall outside the image (shape {tuple(shape)}): "
            + f"{positions[out_of_bounds].tolist()}"
        )

    padded = np.pad(image, ((rad, rad), (rad, rad)), mode="constant")
    stamps = np.array(
        [
            padded[row : row + 2 * rad + 1, col : col + 2 * rad + 1]
            for row, col in int_pos
        ]
    )

    return stamps, int_pos, offsets


def register_categories(segmentation, tile_wcs, epoch_wcs, int_pos, shape,
                        object_number):
    """Sample the tile segmentation at an exposure stamp's own pixel centres.

    @sc [decision:preparation.categorical_registration]
    Each exposure-stamp pixel centre is mapped through the exposure WCS to the
    sky and through the tile WCS to the tile grid (zero-based pixel
    centres), and takes the label of the nearest tile pixel, ``floor(x +
    0.5)``. Nothing is resampled but integer labels; the image, weight and
    flag stamps stay on their native grid.

    Parameters
    ----------
    segmentation : numpy.ndarray
        Full tile segmentation labelled with catalogue NUMBERs (0 sky, -1
        detections absent from the joined catalogue).
    tile_wcs, epoch_wcs : astropy.wcs.WCS
        Tile and exposure-CCD WCSs.
    int_pos : array_like
        The stamp's rounded extraction centre, [row, col], as returned by
        :func:`get_stamps`.
    shape : tuple
        Stamp shape.
    object_number : int
        The target's catalogue NUMBER.

    Returns
    -------
    dict
        ``SEG_VIGNET`` (int32 labels), ``NEIGHBOUR`` (any nonzero label
        other than the target, including -1) and ``OFF_TILE`` (nearest tile
        pixel outside the tile), all of shape ``shape``.
    """
    row, col = np.indices(shape, dtype=float)
    xy = np.stack(
        (col - shape[1] // 2 + int_pos[1], row - shape[0] // 2 + int_pos[0]),
        axis=-1,
    )
    world = epoch_wcs.all_pix2world(xy.reshape(-1, 2), 0)
    tile_xy = tile_wcs.all_world2pix(world, 0).reshape(*shape, 2)
    x, y = np.floor(tile_xy + 0.5).astype(np.int64).transpose(2, 0, 1)
    inside = (
        (x >= 0) & (x < segmentation.shape[1])
        & (y >= 0) & (y < segmentation.shape[0])
    )
    seg = np.zeros(shape, dtype=np.int32)
    seg[inside] = segmentation[y[inside], x[inside]]
    neighbour = (seg != 0) & (seg != object_number)
    return dict(SEG_VIGNET=seg, NEIGHBOUR=neighbour, OFF_TILE=~inside)


class VignetMaker(object):
    """Vignet Maker.

    This class handles the creation of vignets.

    Parameters
    ----------
    galcat_path : str
        Path to catalogue containing the positions
    pos_type : str
        Options are ``PIX`` or ``SPHE``
        - ``PIX`` : position in pixel coordinates
        - ``SPHE`` : position in world coordinates
    pos_params : list
        Parameters to use as positions, e.g. ``['xpos', 'ypos']``
    output_dir : str
        Path to the output directory
    image_num : str
        Image numbering

    """

    def __init__(
        self,
        galcat_path,
        pos_type,
        pos_params,
        output_dir,
        image_num,
        w_log,
    ):

        self._galcat_path = galcat_path
        self._output_dir = output_dir
        self._image_num = image_num
        self._w_log = w_log
        self._pos = self.get_pos(pos_params)
        self._pos_type = pos_type

    def process(self, image_path_list, rad, prefix):
        """Process.

        Main function to create the stamps.

        Parameters
        ----------
        image_path_list : list
            List of path for the input images
        rad : int
            Radius to use for the stamps
        prefix : str
            Prefix of the output file

        """
        # Loop over input image files
        for _prefix, img in zip(prefix, image_path_list):
            image_path = img

            # Set x and y positions according to input coordinate type
            if self._pos_type == "PIX":
                # Cartesian pixel coordinates: leave as is
                pos = self._pos

            elif self._pos_type == "SPHE":
                # Spherical world coordinates: transform using image header WCS
                pos = convert_pos(image_path)

            else:
                raise ValueError(
                    f"Invalid coordinates type {self._pos_type}; allowed are"
                    + " 'PIX' (Cartesian pixel coordinates) and "
                    + "'SPHE' (spherical world coordinates))"
                )

            # Single-epoch (tile) path: the coadd-centroid offset is not
            # consumed here (only the multi-epoch path feeds the ngmix
            # centroid prior), so the extraction bookkeeping is discarded.
            vign, _, _ = self._get_stamp(image_path, pos - 1, rad)

            save_vignet(
                vign,
                self._galcat_path,
                self._output_dir,
                _prefix,
                self._image_num,
            )

    def get_pos(self, pos_params):
        """Get Positions.

        Get the positions according to the position parameter column names
        from the SExtractor cinput atalogue.

        Parameters
        ----------
        pos_params : list
            column names (SExtractor output parameters) to use as
            positions for x and y (ra and dec); length has to be 2

        Returns
        -------
        numpy.ndarray
            Array of the positions

        """
        file = file_io.FITSCatalogue(self._galcat_path, SEx_catalogue=True)
        file.open()

        pos = np.array(
            [file.get_data()[pos_params[1]], file.get_data()[pos_params[0]]]
        ).T

        file.close()

        return pos

    def convert_pos(self, image_path):
        """Convert Position.

        Convert positions from world coordinates to pixel coordinates using
        image header WCS.

        Parameters
        ----------
        image_path : str
            Path to the image from where the stamp are created

        Returns
        -------
        numpy.ndarray
            New positions in pixel coordinates

        """
        # Get image header
        file = file_io.FITSCatalogue(image_path)
        file.open()
        head = file.get_header(0)
        file.close()

        # Get WCS transformation matrix
        wcs = WCS(head)

        # Create copy of input positions
        pos_tmp = np.copy(self._pos)

        # Exchange x and y
        pos_tmp[:, [0, 1]] = pos_tmp[:, [1, 0]]

        # Transform from world to pixel coordinates
        new_pos = wcs.all_world2pix(pos_tmp, 1)

        # Exchange x and y back to original
        new_pos[:, [0, 1]] = new_pos[:, [1, 0]]

        return new_pos

    def _get_stamp(self, img_path, pos, rad):
        """Get Stamp.

        Extract stamps at given positions in the image.

        Parameters
        ----------
        img_path : str
            Path to the image
        pos : numpy.ndarray
            Array of positions for the vignet's centres
        rad : int
            Radius of the stamp, must be odd

        Returns
        -------
        stamps : numpy.ndarray
            Array containing the vignets
        int_pos : numpy.ndarray
            ``(N, 2)`` rounded ``[row, col]`` extraction pixels
        offsets : numpy.ndarray
            ``(N, 2)`` sub-pixel ``[row, col]`` offsets (see
            :func:`get_stamps`)

        """
        try:
            img_file = file_io.FITSCatalogue(img_path)
        except:
            self._w_log.info(f"Error while getting file {img_path}")
            raise

        try:
            img_file.open()
        except:
            self._w_log.info(f"Error while opening file {img_path}")
            raise

        try:
            img = img_file.get_data(0)
        except:
            self._w_log.info(
                f"Error while reading data from {img_path}"
            )
            raise
        img_file.close()

        return get_stamps(img, pos, int(rad))

    def _get_stamp_me(self, image_dirs, image_pattern):
        """Get Stamp Multi-Epoch.

        Get stamps for multi-epoch data.

        Parameters
        ----------
        image_dirs : list
            Path to directories to search for input images
        image_pattern : str
            Common part of the file names

        Returns
        -------
        dict
            Dictionary containing object id and vignets for each epoch

        @sc [decision:preparation.stamp_positioning_and_padding]

        @sc [label:coupling] vignette-centroid-rounding
        Each epoch stores the [row, col] ``OFFSET`` and ``INT_POS`` from
        extraction with its vignette. The ngmix "wcs" centroid prior must share
        that rounding; ``INT_POS + OFFSET`` reconstructs the absolute exposure
        centroid for diagnostics.
        """
        cat = file_io.FITSCatalogue(self._galcat_path, SEx_catalogue=True)
        cat.open()

        all_id = np.copy(cat.get_data()["NUMBER"])
        n_epoch = np.copy(cat.get_data()["N_EPOCH"])
        # Image epochs also carry the tile segmentation registered on their
        # own grid; SEG_LABEL maps check-image labels to the joined NUMBERs.
        categories = None
        if image_pattern == "image":
            data = cat.get_data()
            tile_seg = relabel(
                fits.getdata(self._segmentation_path),
                data["SEG_LABEL"], data["NUMBER"],
            )
            tile_wcs = WCS(fits.getheader(self._segmentation_path))
            categories = {}

        list_ext_name = cat.get_ext_name()
        hdu_ind = [
            i for i in range(len(list_ext_name)) if "EPOCH" in list_ext_name[i]
        ]

        final_list = []
        for hdu_index in hdu_ind:
            try:
                exp_names = cat.get_data(hdu_index)["EXP_NAME"]
            except:
                raise KeyError(
                    f"Problem with key 'EXP_NAME' in file {self._galcat_path}"
                    + f" HDU #{hdu_index}"
                )
            if len(exp_names) == 0:
                if len(all_id) == 0:
                    continue  # A valid zero-object tile has empty EPOCH HDUs.
                raise IndexError(
                    f"EXP_NAME list is empty in file {self._galcat_path}"     
                    + f" HDU #{hdu_index}"                                      
                )
            exp_name = exp_names[0]
            ccd_list = list(set(cat.get_data(hdu_index)["CCD_N"]))
            array_vign = None
            array_id = None
            array_exp_name = None
            array_offset = None
            array_int_pos = None

            for ccd in ccd_list:

                if ccd == -1:
                    continue

                # Look for input image
                found = False
                image_name = f"{image_pattern}-{exp_name}-{ccd}.fits"
                for image_dir in image_dirs:
                    img_path = f"{image_dir}/{image_name}"
                    if os.path.exists(img_path):
                        found = True
                        break
                if not found:
                    raise FileNotFoundError(
                        f"Could not find image {image_name}"
                    )

                ind_obj = np.where(cat.get_data(hdu_index)["CCD_N"] == ccd)[0]
                obj_id = all_id[ind_obj]

                wcs_file = self._f_wcs_file[exp_name][ccd]["WCS"]
                pos = np.array(
                    wcs_file.all_world2pix(
                        self._pos[:, 1][ind_obj],
                        self._pos[:, 0][ind_obj],
                        1,
                    )
                ).T
                pos[:, [0, 1]] = pos[:, [1, 0]]

                tmp_vign, tmp_int_pos, tmp_offset = self._get_stamp(
                    img_path, pos - 1, self._rad
                )

                if categories is not None:
                    for number, centre in zip(obj_id, tmp_int_pos):
                        maps = register_categories(
                            tile_seg, tile_wcs, wcs_file, centre,
                            tmp_vign.shape[1:], int(number),
                        )
                        categories[int(number), f"{exp_name}-{ccd}"] = maps

                if array_vign is None:
                    array_vign = np.copy(tmp_vign)
                else:
                    array_vign = np.concatenate((array_vign, np.copy(tmp_vign)))

                if array_offset is None:
                    array_offset = np.copy(tmp_offset)
                else:
                    array_offset = np.concatenate(
                        (array_offset, np.copy(tmp_offset))
                    )

                if array_int_pos is None:
                    array_int_pos = np.copy(tmp_int_pos)
                else:
                    array_int_pos = np.concatenate(
                        (array_int_pos, np.copy(tmp_int_pos))
                    )

                if array_id is None:
                    array_id = np.copy(obj_id)
                else:
                    array_id = np.concatenate((array_id, np.copy(obj_id)))

                exp_name_tmp = np.array(
                    [exp_name + "-" + str(ccd) for i in range(len(obj_id))]
                )
                if array_exp_name is None:
                    array_exp_name = exp_name_tmp
                else:
                    array_exp_name = np.concatenate((array_exp_name, exp_name_tmp))

            if array_id is not None:
                final_list.append(
                    [
                        array_id,
                        array_vign,
                        array_exp_name,
                        array_offset,
                        array_int_pos,
                    ]
                )
            else:
                self._w_log.info(
                    f"All CCDs skipped for exposure {exp_name} "
                    + f"[{image_pattern}]"
                    + " (ccd == -1 for all); epoch excluded from output"
                )

        cat.close()

        output_dict = {}
        for id_tmp in all_id:

            output_dict[id_tmp] = {}
            counter = 0

            for j in range(len(final_list)):

                where_res = np.where(final_list[j][0] == id_tmp)[0]

                if len(where_res) != 0:
                    index = final_list[j][2][where_res[0]]
                    output_dict[id_tmp][index] = {}
                    output_dict[id_tmp][index]["VIGNET"] = final_list[j][1][
                        where_res[0]
                    ]
                    # OFFSET and INT_POS: see vignette-centroid-rounding.
                    output_dict[id_tmp][index]["OFFSET"] = final_list[j][3][
                        where_res[0]
                    ]
                    output_dict[id_tmp][index]["INT_POS"] = final_list[j][4][
                        where_res[0]
                    ]
                    if categories is not None:
                        output_dict[id_tmp][index].update(
                            categories[int(id_tmp), index]
                        )
                    counter += 1

            if counter == 0:
                output_dict[id_tmp] = "empty"

        return output_dict

    def process_me(
        self, image_dirs, image_pattern, f_wcs_path, rad, segmentation_path,
        stamp_format="sqlite",
    ):
        """Process Multi-Epoch.

        Main function to create the stamps in the multi-epoch case.

        Parameters
        ----------
        image_dirs : list
            Directories of image locations.
            Each list item contains sublist in which images are searched.
            Length of outer list has to match image_pattern, or be single item.
        image_pattern : list
            Common part of each kind of file names
        f_wcs_path : str
            Path to the log file containing the WCS for each CCDs
        rad : int
            Radius of the stamp, must be an odd integer
        segmentation_path : str
            Tile SExtractor SEGMENTATION check image; ``image`` epochs gain
            the :func:`register_categories` maps.
        stamp_format : {"sqlite", "hdf5"}, optional
            Format of the stamp stores written (see
            :mod:`shapepipe.pipeline.stamp_store`); default ``sqlite``

        """
        self._f_wcs_file = SqliteDict(f_wcs_path)
        self._stamp_format = stamp_format
        self._rad = rad
        self._segmentation_path = segmentation_path

        for idx in range(len(image_pattern)):

            if len(image_dirs) != len(image_pattern):
                index = 0
            else:
                index = idx

            self._w_log.info(f"Processing {image_pattern[idx]} vignets")
            output_dict = self._get_stamp_me(
                image_dirs[index],
                image_pattern[idx],
            )

            self._save_vignet_me(output_dict, image_pattern[idx])

        self._f_wcs_file.close()

    def _save_vignet_me(self, output_dict, prefix):
        """Save vignet Multi-Epoch.

        Save vignets for the multi-epoch case.

        Parameters
        ----------
        output_dict : dict
            Dictionary containing object id and vignets for each epoch.
        prefix : str
            Prefix to use for the output file name

        """
        save_stamp_store(
            f"{self._output_dir}/{prefix}_vignet{self._image_num}",
            output_dict,
            self._stamp_format,
        )


def get_original_vignet(galcat_path):
    """Get Original Vignet.

    Get the vignets from the SExtractor catalogue.

    Parameters
    ----------
    galcat_path : str
        Path to the SExtractor catalogue

    Returns
    -------
    numpy.ndarray
        Array containing the vignets

    """
    file = file_io.FITSCatalogue(galcat_path, SEx_catalogue=True)
    file.open()

    vignet = file.get_data()["VIGNET"]

    file.close()

    return vignet


def make_mask(galcat_path, mask_value):
    """Make Mask.

    Change the value of the SExtractor mask in the vignet.

    Parameters
    ----------
    galcat_path : str
        Path to the SExtractor catalogue
    mask_value : float
        New value of the mask

    Returns
    -------
    numpy.ndarray
        Array of the vignets with the new mask value

    """
    vignet = get_original_vignet(galcat_path)

    vignet[np.where(vignet < -1e29)] = mask_value

    return vignet


def save_vignet(vignet, sexcat_path, output_dir, prefix, image_num):
    """Save Vignet.

    Save the vignet to a SExtractor format catalogue.

    Parameters
    ----------
    vignet : numpy.ndarray
        Array containing the vignets to be saved
    sexcat_path : str
        Path to the original SExtractor catalogue
    output_dir : str
        Path to the output directory
    prefix : str
        Prefix to use for the output file name
    image_num : str
        Image numbering

    """
    output_name = f"{output_dir}/{prefix}_vignet{image_num}.fits"

    file = file_io.FITSCatalogue(
        output_name,
        SEx_catalogue=True,
        open_mode=file_io.BaseCatalogue.OpenMode.ReadWrite,
    )

    file.save_as_fits(vignet, names=["VIGNET"], sex_cat_path=sexcat_path)
