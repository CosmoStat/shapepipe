"""STAMP STORE.

Per-tile postage-stamp stores, as SqliteDict or as one contiguous HDF5 file.

The vignette and PSF writers (``vignetmaker``, ``psfex_interp``) build one
dict per tile, keyed by the object's ``NUMBER``, whose value is the string
``"empty"`` or a dict of epochs ``{"<exp>-<ccd>": {field: value, ...}}``. A
field is a numpy array (``VIGNET``, ``OFFSET``, ``INT_POS``, ...), a Python
scalar, or a dict of these (``SHAPES``). :func:`save_stamp_store` writes that
dict in either format; :func:`open_stamp_store` opens either as a read-only
mapping that returns the same values, so readers need not know the format.

HDF5 layout (uncompressed, contiguous datasets)::

    /objects/id      int64 (n_obj,)    NUMBER, in insertion order
    /objects/start   int64 (n_obj,)    first stamp row of the object
    /objects/count   int64 (n_obj,)    number of epochs; 0 means "empty"
    /stamps/epoch    bytes (n_rows,)   the "<exp>-<ccd>" epoch key
    /stamps/<field>  (n_rows, ...)     one dataset per field, e.g. VIGNET
    /stamps/<field>/<col>              nested dict fields, e.g. SHAPES/HSM_G1_PSF
    /present/<leaf>  bool (n_rows,)    only for a field some epochs lack

An object's epochs are rows ``start:start + count``, in the order the epoch
dict had; ngmix's random-number draws follow that order. ``/stamps`` carries
the attribute ``leaves``, the field paths in their dict order; a dataset
holding Python scalars carries ``python = True``.

Convert or check an existing store with::

    python -m shapepipe.pipeline.stamp_store convert in.sqlite out.h5
    python -m shapepipe.pipeline.stamp_store verify in.sqlite out.h5

"""

import argparse
from collections.abc import Mapping
from pathlib import Path

import h5py
import numpy as np
from sqlitedict import SqliteDict

#: File suffix of each stamp-store format, the values of a module's
#: ``STAMP_FORMAT`` option.
STAMP_SUFFIX = {"sqlite": ".sqlite", "hdf5": ".h5"}

_PYTHON_SCALARS = (bool, int, float)


def get_stamp_format(config, section):
    """Read a module's ``STAMP_FORMAT`` option (default ``sqlite``).

    Raises
    ------
    ValueError
        If the value is not a key of :data:`STAMP_SUFFIX`

    """
    if not config.has_option(section, "STAMP_FORMAT"):
        return "sqlite"
    stamp_format = config.getexpanded(section, "STAMP_FORMAT").strip()
    if stamp_format not in STAMP_SUFFIX:
        raise ValueError(
            f"Invalid STAMP_FORMAT '{stamp_format}' in [{section}]; expected"
            + f" one of {list(STAMP_SUFFIX)}"
        )
    return stamp_format


def save_stamp_store(stem, data, stamp_format="sqlite"):
    """Write a per-object stamp dict to ``stem`` plus the format's suffix.

    Parameters
    ----------
    stem : str
        Output path without suffix
    data : dict
        Object ``NUMBER`` -> ``"empty"`` or epoch dict, in catalogue order
    stamp_format : {"sqlite", "hdf5"}
        Store format

    Returns
    -------
    str
        Path written

    """
    path = stem + STAMP_SUFFIX[stamp_format]
    if stamp_format == "hdf5":
        write_hdf5_stamp_store(path, data)
    else:
        output_file = SqliteDict(path)
        for key in data.keys():
            output_file[str(key)] = data[key]
        output_file.commit()
        output_file.close()
    return path


def open_stamp_store(path):
    """Open a stamp store read-only, choosing the reader by suffix.

    ``.h5`` opens a :class:`HDF5StampStore`; anything else a read-only
    :class:`sqlitedict.SqliteDict`. Both are mappings from ``str(NUMBER)``
    to ``"empty"`` or the epoch dict, and both are context managers.

    """
    if Path(path).suffix == STAMP_SUFFIX["hdf5"]:
        return HDF5StampStore(path)
    return SqliteDict(path, flag="r")


def _leaves(fields, prefix=""):
    """Yield ``(leaf path, value)`` of an epoch's fields, in dict order."""
    for name, value in fields.items():
        if isinstance(value, dict):
            yield from _leaves(value, f"{prefix}{name}/")
        else:
            yield prefix + name, value


def _schema(value):
    """``(dtype, shape, python)`` describing one leaf value."""
    python = isinstance(value, _PYTHON_SCALARS)
    value = np.asarray(value)
    return value.dtype, value.shape, python


def write_hdf5_stamp_store(path, store, batch=4096):
    """Write a per-object stamp mapping as an HDF5 stamp store.

    ``store`` is iterated twice through ``items()``: once for the schema,
    once to fill the datasets ``batch`` rows at a time.

    Raises
    ------
    ValueError
        If a field changes dtype, shape or kind between epochs, or epochs
        order their fields inconsistently

    """
    ids, counts = [], []
    order = []
    schema, n_present = {}, {}
    epoch_len = 1
    for key, value in store.items():
        ids.append(int(key))
        if not isinstance(value, dict):
            counts.append(0)
            continue
        counts.append(len(value))
        for epoch, fields in value.items():
            epoch_len = max(epoch_len, len(epoch.encode()))
            previous = None
            for leaf, leaf_value in _leaves(fields):
                if leaf not in schema:
                    schema[leaf] = _schema(leaf_value)
                    n_present[leaf] = 0
                    at = order.index(previous) + 1 if previous else 0
                    order.insert(at, leaf)
                elif _schema(leaf_value) != schema[leaf]:
                    raise ValueError(
                        f"Field '{leaf}' of object {key} epoch {epoch} is"
                        + f" {_schema(leaf_value)}, earlier"
                        + f" {schema[leaf]}"
                    )
                n_present[leaf] += 1
                previous = leaf

    counts = np.array(counts, dtype=np.int64)
    n_rows = int(counts.sum())
    partial = [leaf for leaf in order if n_present[leaf] < n_rows]

    with h5py.File(path, "w") as h5:
        objects = h5.create_group("objects")
        objects["id"] = np.array(ids, dtype=np.int64)
        objects["start"] = np.cumsum(counts) - counts
        objects["count"] = counts
        stamps = h5.create_group("stamps")
        stamps.attrs["leaves"] = order
        dsets = {"epoch": stamps.create_dataset(
            "epoch", (n_rows,), dtype=f"S{epoch_len}"
        )}
        for leaf in order:
            dtype, shape, python = schema[leaf]
            dsets[leaf] = stamps.create_dataset(
                leaf, (n_rows, *shape), dtype=dtype
            )
            if python:
                dsets[leaf].attrs["python"] = True
        for leaf in partial:
            dsets[f"present/{leaf}"] = h5.create_dataset(
                f"present/{leaf}", (n_rows,), dtype=bool
            )

        bufs = {
            name: np.zeros((batch, *dset.shape[1:]), dtype=dset.dtype)
            for name, dset in dsets.items()
        }
        row = filled = 0

        def flush():
            if not filled:
                return
            for name, dset in dsets.items():
                dset[row - filled:row] = bufs[name][:filled]
            for leaf in partial:
                bufs[leaf][:] = 0
                bufs[f"present/{leaf}"][:] = False

        for key, value in store.items():
            if not isinstance(value, dict):
                continue
            for epoch, fields in value.items():
                bufs["epoch"][filled] = epoch.encode()
                leaves = list(_leaves(fields))
                names = [leaf for leaf, _ in leaves]
                if names != [leaf for leaf in order if leaf in names]:
                    raise ValueError(
                        f"Object {key} epoch {epoch} orders its fields"
                        + f" {names}, inconsistent with {order}"
                    )
                for leaf, leaf_value in leaves:
                    bufs[leaf][filled] = leaf_value
                    if leaf in partial:
                        bufs[f"present/{leaf}"][filled] = True
                filled += 1
                row += 1
                if filled == batch:
                    flush()
                    filled = 0
        flush()


class HDF5StampStore(Mapping):
    """Read-only mapping over an HDF5 stamp store.

    ``store[key]`` (``key`` the ``NUMBER`` as ``str`` or ``int``) returns what
    the SqliteDict store returned: ``"empty"``, or the epoch dict with fields
    in their original order, arrays of the original dtype and shape, and
    Python scalars as Python scalars. Epoch keys are ``str``. Each lookup
    reads one slice per dataset. Iteration yields ``str(NUMBER)`` in
    catalogue order.

    The object index is loaded at open: ``ids``, ``start`` and ``count``
    (numpy arrays). :meth:`read_rows` reads stamp rows in bulk.

    """

    def __init__(self, path):
        self.path = Path(path)
        self._h5 = h5py.File(path, "r", locking=False)
        objects = self._h5["objects"]
        self.ids = objects["id"][:]
        self.start = objects["start"][:]
        self.count = objects["count"][:]
        self._row = dict(zip(self.ids.tolist(), range(len(self.ids))))
        stamps = self._h5["stamps"]
        self.leaves = [str(leaf) for leaf in stamps.attrs["leaves"]]
        present = self._h5.get("present")
        self._fields = [
            (
                leaf.split("/"),
                stamps[leaf],
                bool(stamps[leaf].attrs.get("python", False)),
                present[leaf] if present is not None and leaf in present
                else None,
            )
            for leaf in self.leaves
        ]
        self._epoch = stamps["epoch"]

    def __getitem__(self, key):
        try:
            i = self._row[int(key)]
        except (TypeError, ValueError):
            raise KeyError(key) from None
        count = int(self.count[i])
        if count == 0:
            return "empty"
        start = int(self.start[i])
        stop = start + count
        epochs = [{} for _ in range(count)]
        for path, dset, python, present in self._fields:
            block = dset[start:stop]
            mask = present[start:stop] if present is not None else None
            for j, epoch in enumerate(epochs):
                if mask is not None and not mask[j]:
                    continue
                for name in path[:-1]:
                    epoch = epoch.setdefault(name, {})
                epoch[path[-1]] = block[j].item() if python else block[j]
        names = [name.decode() for name in self._epoch[start:stop]]
        return dict(zip(names, epochs))

    def __iter__(self):
        return (str(i) for i in self.ids.tolist())

    def __len__(self):
        return len(self.ids)

    def read_rows(self, start=0, stop=None):
        """Read stamp rows ``start:stop`` of every dataset.

        Returns
        -------
        dict
            ``"epoch"`` (``str`` array) and each leaf (``"VIGNET"``,
            ``"SHAPES/HSM_G1_PSF"``, ...) to its rows; a leaf some epochs lack
            also gives ``"present/<leaf>"``, its boolean mask, with zeros in
            the leaf's absent rows. Object ``i`` owns rows
            ``start[i]:start[i] + count[i]``.

        """
        out = {"epoch": self._epoch.asstr()[start:stop]}
        for leaf, (_, dset, _, present) in zip(self.leaves, self._fields):
            out[leaf] = dset[start:stop]
            if present is not None:
                out[f"present/{leaf}"] = present[start:stop]
        return out

    def close(self):
        """Close the HDF5 file."""
        self._h5.close()

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()


def same_value(a, b):
    """Whether two store values are identical.

    Dicts must have equal keys in the same order; arrays the same dtype,
    shape and bytes; scalars the same type and value (NaN equals NaN).

    """
    if isinstance(a, dict) or isinstance(b, dict):
        return (
            isinstance(a, dict) and isinstance(b, dict)
            and list(a) == list(b)
            and all(same_value(a[k], b[k]) for k in a)
        )
    if isinstance(a, np.ndarray) or isinstance(b, np.ndarray):
        return (
            isinstance(a, np.ndarray) and isinstance(b, np.ndarray)
            and a.dtype == b.dtype and a.shape == b.shape
            and a.tobytes() == b.tobytes()
        )
    return type(a) is type(b) and (a == b or (a != a and b != b))


def _convert(args):
    from shapepipe.pipeline.sqlite_store import ImmutableSqliteDict

    with ImmutableSqliteDict(args.sqlite) as store:
        write_hdf5_stamp_store(args.h5, store)


def _verify(args):
    from shapepipe.pipeline.sqlite_store import ImmutableSqliteDict

    with ImmutableSqliteDict(args.sqlite) as ref, \
            HDF5StampStore(args.h5) as h5:
        if list(ref) != list(h5):
            raise SystemExit(f"{args.h5}: object keys or order differ")
        for key, value in ref.items():
            if not same_value(value, h5[key]):
                raise SystemExit(f"{args.h5}: object {key} differs")
        print(f"{args.h5}: {len(h5)} objects identical to {args.sqlite}")


def main(argv=None):
    """Command-line entry: ``convert`` or ``verify`` a SqliteDict store."""
    parser = argparse.ArgumentParser(prog="python -m " + __spec__.name)
    sub = parser.add_subparsers(required=True)
    for name, func, text in (
        ("convert", _convert, "write the SqliteDict store as HDF5"),
        ("verify", _verify, "check an HDF5 store equals its SqliteDict"),
    ):
        cmd = sub.add_parser(name, help=text)
        cmd.add_argument("sqlite")
        cmd.add_argument("h5")
        cmd.set_defaults(func=func)
    args = parser.parse_args(argv)
    args.func(args)


if __name__ == "__main__":
    main()
