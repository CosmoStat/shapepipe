# The v2.1.0 run kit (stack 1)

The shell-and-Python kit that ran the first v2.1.0-edge patches on the five
Alliance clusters, kept here verbatim from `cailmdaley/unions-v210-edge` so
runs it already launched can finish and its fixes have a home. Its successor
is the workflow itself: `sp stage`, `sp submit`, `sp status` and
`sp run --in-allocation` (workflow/README.md, "Campaigns as shards"), with
each cluster's facts in `profiles/<machine>/` and the `machines:` table of
`workflow/config.yaml`. New campaigns use those; this directory goes once the
kit's last runs are collected.

`kit/v210` expects its own repository layout (`patches/<patch>/tiles.txt`,
`results/`) beside `kit/`; run it from a checkout of that layout.
