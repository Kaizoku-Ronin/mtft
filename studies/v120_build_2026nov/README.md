# The v1.2.0 build, waves 15 to 18: registered gate runs (28 November 2026)

Records of the registered gate runs of waves 15 and 16, and the raw transcription behind wave 18's ledger. The forecasts, their
registration times and the outcomes are in the build record (MTFT Python project, `claude/MTFT_v120_Build_Record_Part2.md`). The
tools these scripts check are `mtft.lines.symmetries` (TS-01), `mtft.seats` (SE-01) and `mtft.forecasts` (FC-01). Wave 17
(`mtft.matter.flavour_floors`, FO-01) was checked by its test file alone.

| file | what |
|---|---|
| `wave15_gates.py`, `wave15_gates.json` | wave 15's gates S1–S10 and FF-25's first vacua, run 02:17:45–02:20:21 EST (156 s) |
| `wave16_gates.py`, `wave16_gates.json` | wave 16's gates G1–G17, run 02:44:05–02:44:27 EST (22 s) |
| `wave16_run1_failed.log` | the gate script's first start, which stopped on its own bug before writing a number |
| `wave18_transcription.json` | the forecasts of FF-21 to FF-35 as transcribed from the records (02:48–02:53 EST); `src/mtft/_data/ff_forecasts.json` is its cleaned form |

Run a script from the repository root with `PYTHONPATH=src python3 studies/v120_build_2026nov/<script>`. Each writes its JSON next
to itself.
