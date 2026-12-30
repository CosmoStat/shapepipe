"""Each tile's contributing r exposures, written before Pass 2 plans the exposure graph.

    tile_find_exposures
"""

rule tile_find_exposures:
    output:
        manifest = f"{TILE_DIR}/manifests/tile_find_exposures.json"
    log:
        f"{TILE_DIR}/logs/tile_find_exposures.json"
    params:
        pre = lambda wc: unit_pre("tile_find_exposures", wc.tile),
        out_txt = lambda wc: str(build_index.exp_list_path(RUN_DIR, wc.tile)),
        tiles_dir = INPUTS["tiles"],
        input_type = INPUT_TYPE,
    threads: 1
    resources:
        mem_mb = lambda wc, attempt: 1000 * attempt
    shell:
        "{params.pre}\n"
        "rc=0\n"
        f"python {SCRIPTS}/find_tile_exposures.py"
        " --tile {wildcards.tile}"
        " --tiles-dir '{params.tiles_dir}'"
        " --input-type '{params.input_type}'"
        " --output '{params.out_txt}' || rc=$?\n"
        f"python {SCRIPTS}/completeness.py check tile_find_exposures {{output.manifest}}"
        " --log {log} --job-rc \"$rc\" || rc=1\n"
        "exit $rc\n"
