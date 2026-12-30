# Private furnaces (git-ignored)

Put your own furnaces here, one folder each, `furnaces/private/<name>/furnace.json` plus its DXF
(and optionally `log_<run>.json` for the studio's log overlay). Everything in this folder except this
README is ignored by git, because the repository is public.

`sic-pvt studio` lists these alongside the public examples. `python scripts/build_studio.py --include-private -o <file>`
bundles them into a personal copy of the studio. Never commit that copy.
