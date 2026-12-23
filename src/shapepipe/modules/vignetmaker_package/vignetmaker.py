"""VIGNET MAKER.

This module contains a class to create postage stamps from images.

:Author: Axel Guinot

"""

import os
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from numpy.lib.stride_tricks import sliding_window_view
from scipy.interpolate import RectBivariateSpline

from shapepipe.modules.sextractor_package.match_catalogue import relabel
from shapepipe.pipeline import file_io
from shapepipe.pipeline.sqlite_store import (
    ImmutableSqliteDict,
    write_sqlitedict,
)


def _me_workers():
    """Bounded worker count for multi-epoch extraction/registration."""
    n = os.cpu_count() or 1
    env = os.environ.get("SP_VIGNET_WORKERS")
    if env:
        try:
            return max(1, int(env))
        except ValueError:
            pass
    return max(1, min(8, n))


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

    ny, nx = image.shape
    size = 2 * rad + 1
    n_obj = len(int_pos)
    if n_obj == 0:
        return np.empty((0, size, size), dtype=image.dtype), int_pos, offsets

    rows = int_pos[:, 0]
    cols = int_pos[:, 1]
    interior = (
        (rows >= rad)
        & (rows < ny - rad)
        & (cols >= rad)
        & (cols < nx - rad)
    )
    stamps = np.zeros((n_obj, size, size), dtype=image.dtype)
    if ny >= size and nx >= size:
        windows = sliding_window_view(image, (size, size))
        if np.all(interior):
            stamps[:] = windows[rows - rad, cols - rad]
            return stamps, int_pos, offsets
        if np.any(interior):
            stamps[interior] = windows[
                rows[interior] - rad, cols[interior] - rad
            ]
        edge_idx = np.flatnonzero(~interior)
    else:
        edge_idx = np.arange(n_obj)

    for i in edge_idx:
        r = int(rows[i])
        c = int(cols[i])
        sy0, sy1 = max(r - rad, 0), min(r + rad + 1, ny)
        sx0, sx1 = max(c - rad, 0), min(c + rad + 1, nx)
        dy0 = sy0 - (r - rad)
        dx0 = sx0 - (c - rad)
        stamps[i, dy0 : dy0 + (sy1 - sy0), dx0 : dx0 + (sx1 - sx0)] = image[
            sy0:sy1, sx0:sx1
        ]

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


def register_categories_batch(
    segmentation,
    tile_wcs,
    epoch_wcs,
    centres,
    shape,
    object_numbers,
    chunk=256,
):
    """Batched equivalent of :func:`register_categories` (bit-identical).

    Vectorises the WCSlib ``all_pix2world`` / ``all_world2pix`` round-trip
    across chunks of ``chunk`` stamps on one CCD instead of invoking WCSlib
    once per stamp.
    """
    n_obj = len(object_numbers)
    if n_obj == 0:
        return []
    sh_y, sh_x = int(shape[0]), int(shape[1])
    row0, col0 = np.indices((sh_y, sh_x), dtype=float)
    dcol = (col0 - sh_x // 2).ravel()
    drow = (row0 - sh_y // 2).ravel()
    seg_ny, seg_nx = segmentation.shape
    centres = np.asarray(centres, dtype=float)
    out = [None] * n_obj

    # Build a smooth bicubic spline of (exp_x, exp_y) -> (tile_x, tile_y) on a
    # 32-px grid over the stamp bounding box, with exact WCSlib verification
    # for any pixel within 5e-4 px of a half-integer rounding boundary so
    # integer labels match direct WCSlib evaluation bit-for-bit.
    spl_x = spl_y = None
    if n_obj >= 4:
        xmin = float(centres[:, 1].min()) - sh_x // 2 - 2.0
        xmax = float(centres[:, 1].max()) + (sh_x - sh_x // 2) + 2.0
        ymin = float(centres[:, 0].min()) - sh_y // 2 - 2.0
        ymax = float(centres[:, 0].max()) + (sh_y - sh_y // 2) + 2.0
        nx_g = max(8, int(np.ceil((xmax - xmin) / 32.0)) + 1)
        ny_g = max(8, int(np.ceil((ymax - ymin) / 32.0)) + 1)
        gx = np.linspace(xmin, xmax, nx_g)
        gy = np.linspace(ymin, ymax, ny_g)
        xx_g, yy_g = np.meshgrid(gx, gy)
        w_g = epoch_wcs.all_pix2world(
            np.column_stack((xx_g.ravel(), yy_g.ravel())), 0
        )
        t_g = tile_wcs.all_world2pix(w_g, 0).reshape(ny_g, nx_g, 2)
        if np.all(np.isfinite(t_g)):
            spl_x = RectBivariateSpline(gy, gx, t_g[..., 0], kx=3, ky=3)
            spl_y = RectBivariateSpline(gy, gx, t_g[..., 1], kx=3, ky=3)

    for start in range(0, n_obj, chunk):
        stop = min(start + chunk, n_obj)
        m = stop - start
        c_sub = centres[start:stop]
        xs = (c_sub[:, 1:2] + dcol[None, :]).ravel()
        ys = (c_sub[:, 0:1] + drow[None, :]).ravel()
        if spl_x is not None:
            tx_f = spl_x.ev(ys, xs)
            ty_f = spl_y.ev(ys, xs)
            # Re-evaluate any pixel near a half-integer rounding boundary with
            # exact WCSlib so floor(t + 0.5) is guaranteed bit-identical.
            ambig = (
                (np.abs((tx_f + 0.5) - np.round(tx_f + 0.5)) < 5e-4)
                | (np.abs((ty_f + 0.5) - np.round(ty_f + 0.5)) < 5e-4)
            )
            if np.any(ambig):
                w_a = epoch_wcs.all_pix2world(
                    np.column_stack((xs[ambig], ys[ambig])), 0
                )
                t_a = tile_wcs.all_world2pix(w_a, 0)
                tx_f[ambig] = t_a[:, 0]
                ty_f[ambig] = t_a[:, 1]
            tx = np.floor(tx_f + 0.5).astype(np.int64).reshape(m, sh_y, sh_x)
            ty = np.floor(ty_f + 0.5).astype(np.int64).reshape(m, sh_y, sh_x)
        else:
            world = epoch_wcs.all_pix2world(np.column_stack((xs, ys)), 0)
            tile_xy = tile_wcs.all_world2pix(world, 0).reshape(m, sh_y, sh_x, 2)
            tx = np.floor(tile_xy[..., 0] + 0.5).astype(np.int64)
            ty = np.floor(tile_xy[..., 1] + 0.5).astype(np.int64)
        inside = (tx >= 0) & (tx < seg_nx) & (ty >= 0) & (ty < seg_ny)
        segs = np.zeros((m, sh_y, sh_x), dtype=np.int32)
        segs[inside] = segmentation[ty[inside], tx[inside]]
        for k in range(m):
            seg_k = segs[k]
            num_k = int(object_numbers[start + k])
            out[start + k] = dict(
                SEG_VIGNET=seg_k,
                NEIGHBOUR=(seg_k != 0) & (seg_k != num_k),
                OFF_TILE=~inside[k],
            )
    return out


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
                pos = self.convert_pos(image_path)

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

    def _prepare_me_plan(self):
        """Parse sexcat epochs and per-CCD pixel positions once for all patterns."""
        cat = file_io.FITSCatalogue(self._galcat_path, SEx_catalogue=True)
        cat.open()
        data = cat.get_data()
        all_id = np.copy(data["NUMBER"])
        seg_label = (
            np.copy(data["SEG_LABEL"])
            if "SEG_LABEL" in data.names
            else None
        )
        list_ext_name = cat.get_ext_name()
        hdu_ind = [
            i for i in range(len(list_ext_name)) if "EPOCH" in list_ext_name[i]
        ]

        epochs = []
        for hdu_index in hdu_ind:
            hdu_data = cat.get_data(hdu_index)
            try:
                exp_names = hdu_data["EXP_NAME"]
            except Exception:
                cat.close()
                raise KeyError(
                    f"Problem with key 'EXP_NAME' in file {self._galcat_path}"
                    + f" HDU #{hdu_index}"
                )
            if len(exp_names) == 0:
                if len(all_id) == 0:
                    continue  # A valid zero-object tile has empty EPOCH HDUs.
                cat.close()
                raise IndexError(
                    f"EXP_NAME list is empty in file {self._galcat_path}"
                    + f" HDU #{hdu_index}"
                )
            exp_name = exp_names[0]
            ccd_col = np.asarray(hdu_data["CCD_N"])
            valid_ccds = [c for c in sorted(set(ccd_col.tolist())) if c != -1]
            ccds = []
            if valid_ccds:
                exp_wcs_map = self._f_wcs_file[exp_name]
                for ccd in valid_ccds:
                    ind_obj = np.flatnonzero(ccd_col == ccd)
                    obj_id = all_id[ind_obj]
                    wcs_file = exp_wcs_map[ccd]["WCS"]
                    pos = np.array(
                        wcs_file.all_world2pix(
                            self._pos[ind_obj, 1],
                            self._pos[ind_obj, 0],
                            1,
                        )
                    ).T
                    pos[:, [0, 1]] = pos[:, [1, 0]]
                    ccds.append((ccd, obj_id, pos - 1.0, wcs_file))
            epochs.append((exp_name, ccds))
        cat.close()
        return {
            "all_id": all_id,
            "seg_label": seg_label,
            "epochs": epochs,
        }

    def _get_stamp_me(self, image_dirs, image_pattern, _plan=None):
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
        plan = _plan if _plan is not None else self._prepare_me_plan()
        all_id = plan["all_id"]

        # Image epochs also carry the tile segmentation registered on their
        # own grid; SEG_LABEL maps check-image labels to the joined NUMBERs.
        tile_seg = None
        tile_wcs = None
        if image_pattern == "image":
            tile_seg = relabel(
                fits.getdata(self._segmentation_path),
                plan["seg_label"],
                all_id,
            )
            tile_wcs = WCS(fits.getheader(self._segmentation_path))

        # Resolve every CCD FITS path upfront so missing files fail fast.
        tasks = []
        for exp_name, ccds in plan["epochs"]:
            if not ccds:
                self._w_log.info(
                    f"All CCDs skipped for exposure {exp_name} "
                    + f"[{image_pattern}]"
                    + " (ccd == -1 for all); epoch excluded from output"
                )
                continue
            for ccd, obj_id, pos0, wcs_file in ccds:
                image_name = f"{image_pattern}-{exp_name}-{ccd}.fits"
                img_path = None
                for image_dir in image_dirs:
                    cand = f"{image_dir}/{image_name}"
                    if os.path.exists(cand):
                        img_path = cand
                        break
                if img_path is None:
                    raise FileNotFoundError(
                        f"Could not find image {image_name}"
                    )
                tasks.append((exp_name, ccd, img_path, obj_id, pos0, wcs_file))

        rad = int(self._rad)

        def _extract_ccd(task):
            exp_name, ccd, img_path, obj_id, pos0, wcs_file = task
            tmp_vign, tmp_int_pos, tmp_offset = self._get_stamp(
                img_path, pos0, rad
            )
            cat_list = None
            if tile_seg is not None:
                cat_list = register_categories_batch(
                    tile_seg,
                    tile_wcs,
                    wcs_file,
                    tmp_int_pos,
                    tmp_vign.shape[1:],
                    obj_id,
                )
            return (
                f"{exp_name}-{ccd}",
                obj_id,
                tmp_vign,
                tmp_offset,
                tmp_int_pos,
                cat_list,
            )

        n_workers = min(_me_workers(), max(1, len(tasks)))
        if n_workers > 1 and len(tasks) > 1:
            with ThreadPoolExecutor(max_workers=n_workers) as pool:
                results = list(pool.map(_extract_ccd, tasks))
        else:
            results = [_extract_ccd(t) for t in tasks]

        # O(N) assembly directly into output_dict indexed by object NUMBER.
        output_dict = {id_tmp: {} for id_tmp in all_id}
        for exp_key, obj_id, vign, offset, int_pos, cat_list in results:
            if cat_list is not None:
                for i in range(len(obj_id)):
                    entry = {
                        "VIGNET": vign[i],
                        "OFFSET": offset[i],
                        "INT_POS": int_pos[i],
                    }
                    entry.update(cat_list[i])
                    output_dict[obj_id[i]][exp_key] = entry
            else:
                for i in range(len(obj_id)):
                    output_dict[obj_id[i]][exp_key] = {
                        "VIGNET": vign[i],
                        "OFFSET": offset[i],
                        "INT_POS": int_pos[i],
                    }

        for id_tmp in all_id:
            if not output_dict[id_tmp]:
                output_dict[id_tmp] = "empty"

        return output_dict

    def process_me(
        self, image_dirs, image_pattern, f_wcs_path, rad, segmentation_path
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

        """
        self._f_wcs_file = ImmutableSqliteDict(f_wcs_path)
        self._rad = rad
        self._segmentation_path = segmentation_path
        plan = self._prepare_me_plan()

        for idx in range(len(image_pattern)):

            if len(image_dirs) != len(image_pattern):
                index = 0
            else:
                index = idx

            self._w_log.info(f"Processing {image_pattern[idx]} vignets")
            output_dict = self._get_stamp_me(
                image_dirs[index],
                image_pattern[idx],
                _plan=plan,
            )

            self._save_vignet_me(output_dict, image_pattern[idx])
            del output_dict

        self._f_wcs_file.close()

    def _save_vignet_me(self, output_dict, prefix):
        """Save vignet Multi-Epoch.

        Save vignets for the multi-epoch case in bulk.

        Parameters
        ----------
        output_dict : dict
            Dictionary containing object id and vignets for each epoch.
        prefix : str
            Prefix to use for the output file name

        """
        output_name = f"{self._output_dir}/{prefix}_vignet{self._image_num}"
        write_sqlitedict(output_name + ".sqlite", output_dict)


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
