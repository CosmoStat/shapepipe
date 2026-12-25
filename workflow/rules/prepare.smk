"""Each tile's r image, and the exposures it is made of, read from its header:

    tile_get_images -> tile_uncompress -> tile_find_exposures
"""

rule tile_get_images:
    output:
        manifest = f"{TILE_DIR}/manifests/tile_get_images.json"
    log:
        f"{TILE_DIR}/logs/tile_get_images.json"
    params:
        pre = lambda wc: unit_pre("tile_get_images", wc.tile)
    threads: 1
    resources:
        mem_mb = lambda wc, attempt: 1000 * attempt
    shell:
        sp_shell("tile_get_images", "config_tile_Git.ini")

rule tile_uncompress:
    input:
        rules.tile_get_images.output.manifest
    output:
        manifest = f"{TILE_DIR}/manifests/tile_uncompress.json"
    log:
        f"{TILE_DIR}/logs/tile_uncompress.json"
    params:
        pre = lambda wc: unit_pre("tile_uncompress", wc.tile)
    threads: 1
    resources:
        mem_mb = lambda wc, attempt: 1000 * attempt
    shell:
        sp_shell("tile_uncompress", "config_tile_Uz.ini")

rule tile_find_exposures:
    input:
        rules.tile_uncompress.output.manifest
    output:
        manifest = f"{TILE_DIR}/manifests/tile_find_exposures.json"
    log:
        f"{TILE_DIR}/logs/tile_find_exposures.json"
    params:
        pre = lambda wc: unit_pre("tile_find_exposures", wc.tile)
    threads: 1
    resources:
        mem_mb = lambda wc, attempt: 1000 * attempt
    shell:
        sp_shell("tile_find_exposures", "config_tile_Fe.ini")
