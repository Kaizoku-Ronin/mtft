r"""mtft.forecasts — the forecast ledger of the MTFT records FF-21 to FF-35: every registered forecast with its probability and
outcome, each record's score checked against its own words, and the Brier score and calibration of the whole (FC-01, 2026-11-28).

EXACT bookkeeping on frozen data (``_data/ff_forecasts.json``).

The records' rule.  Each experiment was registered with a clock-read timestamp before it ran.  The registration wrote forecasts with
probabilities.  The results, appended later and never rewritten, say which came true, with a tally and often a mean Brier score
(1/n) Σ (p − o)², where o is 1 if the forecast event happened.  A forecast at p = 0.3 whose event did not happen scores well, so
"hit" here means only that the event happened (FF-21's F9 is the example).  The transcription keeps each record's notes: an outcome
"missed as run" and later repaired counts as missed, as the records count it.

What the module checks, and what it cannot: it checks that the transcription reproduces every record's tally and printed Brier score
at the printed precision; it cannot check the transcription against the records' text itself, which lives in the Project.  FF-32's
outcomes for F7 and F8 are inferred from its tally and its list of misses, and say so.

Layers:

  records, record, forecasts                  the frozen ledger
  brier, score, check                         per record, against the record's own tally and Brier score
  summary, calibration, decomposition, running
                                              the whole: rates, Brier, baselines, a reliability table, Murphy's decomposition,
                                              and the running score in the order the records were registered
"""
from __future__ import annotations

import json
from functools import lru_cache
from pathlib import Path

_DATA = Path(__file__).resolve().parent / "_data" / "ff_forecasts.json"

BINS = ((0.0, 0.5), (0.5, 0.6), (0.6, 0.7), (0.7, 0.8), (0.8, 0.9), (0.9, 1.0))


@lru_cache(maxsize=1)
def _ledger() -> dict:
    return json.loads(_DATA.read_text(encoding="utf-8"))


def records() -> tuple:
    """The record ids in registration order."""
    return tuple(sorted(_ledger()["records"], key=lambda k: int(k.split("-")[1])))


def record(rid: str) -> dict:
    """One record: its title, path in the Project, registration and results times, forecasts, stated tally and notes."""
    return _ledger()["records"][rid]


def forecasts(rid: str | None = None) -> list:
    """Every forecast as {record, id, p, outcome}, for one record or all."""
    out = []
    for r in (records() if rid is None else (rid,)):
        out.extend({"record": r, **f} for f in record(r)["forecasts"])
    return out


def brier(rows) -> float:
    """The mean of (p − o)²."""
    rows = list(rows)
    return sum((f["p"] - f["outcome"]) ** 2 for f in rows) / len(rows)


def _round_like(x: float, printed: float) -> float:
    s = repr(printed)
    digits = len(s.split(".")[1]) if "." in s else 0
    return round(x, digits)


def score(rid: str) -> dict:
    """A record's n, events that happened, Brier score and mean p, with its own tally beside them."""
    rows = forecasts(rid)
    st = record(rid)["stated"]
    b = brier(rows)
    hits = sum(f["outcome"] for f in rows)
    agrees = hits == st["hits"] and len(rows) == st["n"]
    if st.get("brier") is not None:
        agrees = agrees and _round_like(b, st["brier"]) == st["brier"]
    return {"n": len(rows), "hits": hits, "brier": b, "mean p": sum(f["p"] for f in rows) / len(rows),
            "stated hits": st["hits"], "stated n": st["n"], "stated brier": st.get("brier"), "agrees with the record": agrees}


def check() -> dict:
    """Every record's score against its own words: {record: agrees}, and the records that disagree."""
    s = {r: score(r)["agrees with the record"] for r in records()}
    return {"agree": s, "disagree": [r for r, ok in s.items() if not ok]}


def summary() -> dict:
    """The whole ledger: n, rate of events, mean p, Brier score, and the baselines always-½ (0.25) and climatology (always the
    base rate, b(1 − b))."""
    rows = forecasts()
    n = len(rows)
    rate = sum(f["outcome"] for f in rows) / n
    mp = sum(f["p"] for f in rows) / n
    return {"records": len(records()), "forecasts": n, "events": sum(f["outcome"] for f in rows), "rate": rate, "mean p": mp,
            "mean p - rate": mp - rate, "brier": brier(rows), "always 1/2": 0.25, "climatology": rate * (1 - rate)}


def calibration(bins=BINS) -> list:
    """A reliability table: for each probability bin, n, mean p and the rate at which the events happened (the last bin closed)."""
    rows = forecasts()
    out = []
    for k, (lo, hi) in enumerate(bins):
        last = k == len(bins) - 1
        sel = [f for f in rows if lo <= f["p"] < hi or (last and f["p"] == hi)]
        if sel:
            out.append({"bin": (lo, hi), "n": len(sel), "mean p": sum(f["p"] for f in sel) / len(sel),
                        "rate": sum(f["outcome"] for f in sel) / len(sel)})
    return out


def decomposition(bins=BINS) -> dict:
    """Murphy's decomposition of the Brier score over the bins: reliability − resolution + uncertainty, with the within-bin
    spread of p that makes the identity exact."""
    rows = forecasts()
    n = len(rows)
    rate = sum(f["outcome"] for f in rows) / n
    rel = res = spread = 0.0
    for k, (lo, hi) in enumerate(bins):
        last = k == len(bins) - 1
        sel = [f for f in rows if lo <= f["p"] < hi or (last and f["p"] == hi)]
        if not sel:
            continue
        m = len(sel)
        pb = sum(f["p"] for f in sel) / m
        ob = sum(f["outcome"] for f in sel) / m
        rel += m * (pb - ob) ** 2 / n
        res += m * (ob - rate) ** 2 / n
        # within-bin terms: Σ (p − p̄)² + 2 Σ (p − p̄)(p̄ − o)
        spread += sum((f["p"] - pb) ** 2 + 2 * (f["p"] - pb) * (pb - f["outcome"]) for f in sel) / n
    unc = rate * (1 - rate)
    return {"reliability": rel, "resolution": res, "uncertainty": unc, "within-bin": spread,
            "brier": rel - res + unc + spread, "brier (direct)": brier(rows)}


def running() -> list:
    """The cumulative Brier score and event rate after each record, in registration order."""
    out, acc = [], []
    for r in records():
        acc.extend(forecasts(r))
        out.append({"after": r, "forecasts": len(acc), "brier": brier(acc), "rate": sum(f["outcome"] for f in acc) / len(acc)})
    return out
