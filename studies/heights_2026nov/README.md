# studies/heights_2026nov — provenance for `mtft.surface.zero_mode`

What is here reproduces one file of the package, `src/mtft/surface/_data/zero_mode_reference.json`: the zero-mode tables of three
heights on the two finest meshes of the records.

- `lab/` — four number files of the project records FF-33, FF-34 and FF-35 (27 November 2026), unchanged:
  `ff34_tables_0.json` and `ff34_tables_1.json` (the third mesh, 143,448 nodes), `ff33_post_mesh4_table.json` and
  `ff35_post_mesh4.json` (the fourth mesh, 283,719 nodes). The fourth-mesh files come from post-run checks, which their records
  label DIAGNOSTIC.
- `build_zero_mode_reference.py` — cuts the package's file from them and stamps each source's SHA-1 into it.
  `tests/test_zm01_zero_mode.py` rebuilds the file from `lab/` and compares.

Not here: the records themselves (the plans with their forecasts, results and faults). They are filed in the MTFT Python project
under `claude/experiments/`, as the records behind waves 7 to 9 are. The fit scripts of FF-29 to FF-35 are not package code and are
not here either.
