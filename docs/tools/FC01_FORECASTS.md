# FC-01 — the forecast ledger of FF-21 to FF-35 (2026-11-28)

Module `mtft.forecasts`; frozen ledger `src/mtft/_data/ff_forecasts.json`; tests `tests/test_fc01_forecasts.py`. From the fifteen
project records FF-21 to FF-35 (23–27 November 2026), filed under `claude/experiments/` in the MTFT Python project.

Every one of those experiments was registered with a clock-read timestamp before it ran, with forecasts and their probabilities.
Each results section, appended later and never rewritten, says which forecasts came true, and most give a tally and a mean Brier
score. The ledger holds all 148 forecasts with their probabilities and outcomes, each record's path, its registration and results
times, its own tally and its notes. "Outcome 1" means the forecast event happened. A forecast at p = 0.3 whose event did not happen
is a good call and not a hit, as in FF-21's F9.

What it holds:
- `records`, `record` and `forecasts`: the ledger.
- `brier`, `score` and `check`: each record's score against its own tally and printed Brier score, at the printed precision.
- `summary`, `calibration`, `decomposition` and `running`: the whole ledger. These give rates, the Brier score against two
  baselines (always ½, and always the base rate), a reliability table, Murphy's decomposition (exact with its within-bin term), and
  the running score in registration order.

Status: EXACT bookkeeping on a hand transcription. The transcription reproduces every record's tally and every printed Brier score.
It cannot be checked against the records' text from inside the package, because the records live in the Project. FF-32's outcomes
for F7 and F8 are inferred from its tally and its list of misses, and the ledger says so.

What it finds:
- **148 forecasts, 115 events.** The mean p is 0.709 and the rate 0.777, so on the whole the forecasts were underconfident, by
  0.068. By bin: below 0.5, 12 forecasts at mean p 0.35 came true at 0.58; 0.6–0.7 at 0.79; 0.8–0.9 at 0.89; and 0.9 and above, 27
  forecasts at mean p 0.92, came true at 0.89.
- **Brier 0.1655**, against 0.25 for always ½ and 0.1733 for always the base rate. The forecasts beat a coin clearly and the base
  rate barely. Their resolution (0.0147) only just exceeds their unreliability (0.0117): they knew that most things would work, and
  less often which.
- **The running score** fell from 0.142 after FF-21 to 0.107 after FF-24, and rose to 0.166 after FF-35. The fits of FF-31 to FF-35
  were the hardest to forecast: FF-32 scored 0.40, FF-33 to FF-35 0.23 to 0.25.

Not here: the forecasts of the package's own build waves, which are in the build records of each release.
