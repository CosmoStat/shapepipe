"""One HDF5 file for a run: a table per tile or per exposure, and the commit of the code
in the attributes of its root. merge_final_cat.py and merge_star_cat.py write theirs
with it."""

import json
import sys

import h5py


def column_types(dtype):
    """Each column's type, whatever its byte order, which changes no value."""
    return {n: (dtype[n].base.kind, dtype[n].base.itemsize, dtype[n].shape)
            for n in dtype.names}


def write(output, groups, snapshot_json):
    """Write ``output`` from ``groups``: for each its path, the root attribute that
    counts its tables, its units with their source files, and ``read(unit, source)``,
    which gives a unit's rows and the attributes of its table. One table is in memory
    at a time.

    @sc [label:schema] merged-hdf5-uniform-column-types
    A column has one type in all tables of a group, so that a reader can stack them:
    a table that differs stops the merge, and nothing is written.
    """
    code = json.loads(snapshot_json.read_text())
    output.parent.mkdir(parents=True, exist_ok=True)
    tmp = output.with_name(output.name + ".tmp")
    with h5py.File(tmp, "w") as f:
        for path, count, units, read in groups:
            group, first = f.create_group(path), None
            for unit, source in units:
                rows, attrs = read(unit, source)
                first = first or (unit, rows.dtype)
                a, b = column_types(first[1]), column_types(rows.dtype)
                if a != b:
                    differ = [c for c in {**a, **b} if a.get(c) != b.get(c)]
                    tmp.unlink()
                    sys.exit(f"{output.name}: {', '.join(differ)} differ between "
                             f"{first[0]} and {unit}: {first[1]} and {rows.dtype}")
                # lzf halves the file at no measurable cost, and every h5py reads it.
                table = group.create_dataset(unit, data=rows, compression="lzf")
                table.attrs.update(attrs)
            f.attrs[count] = len(group)
        for key, attr in (("head", "code_head"), ("branch", "code_branch"),
                          ("dirty", "code_dirty"), ("taken_at", "code_snapshot_at")):
            f.attrs[attr] = "unknown" if code[key] is None else code[key]
        if code["dirty"]:
            f.attrs["code_dirty_files"] = "\n".join(code["dirty_files"])
    tmp.replace(output)
