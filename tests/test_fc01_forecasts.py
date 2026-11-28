"""FC-01 (mtft.forecasts): the forecast ledger of the records FF-21 to FF-35 (MTFT Python project, claude/experiments/)."""
from mtft import forecasts as FC


def test_the_ledger_holds_every_record():
    assert FC.records() == tuple(f"FF-{k}" for k in range(21, 36))
    assert len(FC.forecasts()) == 148
    assert {f["record"] for f in FC.forecasts()} == set(FC.records())
    assert all(0 < f["p"] < 1 and f["outcome"] in (0, 1) for f in FC.forecasts())
    assert all(FC.record(r)["path"].startswith("claude/experiments/FF") for r in FC.records())


def test_every_record_agrees_with_its_own_words():
    assert FC.check()["disagree"] == []
    assert abs(FC.score("FF-33")["brier"] - 0.243) < 1e-12 and FC.record("FF-33")["stated"]["brier"] == 0.243
    s = FC.score("FF-21")
    assert (s["hits"], s["n"], round(s["brier"], 2)) == (7, 10, 0.14)       # F9 at 0.3 did not happen: a good call, not a hit
    assert {"id": "F9", "p": 0.3, "outcome": 0} in FC.record("FF-21")["forecasts"]


def test_the_whole():
    s = FC.summary()
    assert (s["forecasts"], s["events"]) == (148, 115)
    assert abs(s["brier"] - 0.165508) < 1e-6 and abs(s["mean p"] - 0.709189) < 1e-6
    assert s["brier"] < s["climatology"] < s["always 1/2"]
    assert s["mean p - rate"] < 0                                               # underconfident on the whole
    cal = FC.calibration()
    assert sum(r["n"] for r in cal) == 148 and [r["n"] for r in cal] == [12, 19, 24, 28, 38, 27]
    d = FC.decomposition()
    assert abs(d["brier"] - d["brier (direct)"]) < 1e-15
    run = FC.running()
    assert run[-1]["brier"] == s["brier"] and round(min(r["brier"] for r in run), 3) == 0.107
