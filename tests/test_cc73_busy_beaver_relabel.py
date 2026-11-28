"""CC-73 (2026-11-28): the Hecke rule is a relabeling, the genus window is a compaction (mtft.busy_beaver §9b)."""
import dataclasses
import random

import pytest

import mtft.busy_beaver as bb

L, R, H = bb.Direction.LEFT, bb.Direction.RIGHT, bb.HALT_STATE


def test_the_three_classical_champions_relabel_into_hecke_machines():
    # recorded on 23 November 2026: (Hecke states, steps, ones)
    want = {2: (6, 8, 4), 3: (7, 16, 6), 4: (10, 109, 13)}
    plain = {2: (4, 6), 3: (6, 14), 4: (13, 107)}
    for n, (states, steps, ones) in want.items():
        tm = bb.classic_champion(n)
        assert tm.run(10_000) == (plain[n][0], plain[n][1], True)
        assert not bb.is_hecke_compatible(n, tm.transitions)          # so the relabeling does something
        r = bb.hecke_relabel(tm)
        assert r.preamble and r.n_states == states
        assert bb.is_hecke_compatible(r.n_states, r.machine.transitions)
        assert r.machine.run(10_000) == (ones, steps, True)
    with pytest.raises(ValueError):
        bb.classic_champion(5)


def test_census_of_write_types_and_the_worst_case():
    assert bb.write_type_census(100) == {"eraser": 29, "filler": 32, "copier": 24, "flipper": 25}
    assert bb.hecke_write_options(0) == (frozenset({0}), frozenset({0}))      # a₁ = 11, a₂ = 3: an eraser
    assert bb.hecke_can_act_as(0, 0, 0) and not bb.hecke_can_act_as(0, 1, 1)
    assert [bb.relabel_states_needed(n) for n in (2, 3, 4, 5, 10, 20)] == [9, 15, 27, 28, 45, 89]
    assert bb.relabel_states_needed(40) is None                                # the 200-trace table runs out
    with pytest.raises(ValueError):
        bb.hecke_write_options(100)                                            # slot 201 is beyond the table


def test_relabeling_keeps_the_run_of_random_machines():
    rng = random.Random(73)
    halted = looping = with_preamble = 0
    for _ in range(300):
        n = rng.choice((2, 3, 4))
        table = {(s, sym): bb.Transition(rng.randint(0, 1), rng.choice((L, R)), rng.choice(list(range(n)) + [H]))
                 for s in range(n) for sym in (0, 1)}
        tm = bb.TuringMachine(n, table)
        r = bb.hecke_relabel(tm)
        assert bb.is_hecke_compatible(r.n_states, r.machine.transitions)
        extra = 2 if r.preamble else 0
        ones, steps, done = tm.run(300)
        ones2, steps2, done2 = r.machine.run(300 + extra)
        assert done2 == done and ones2 == ones and steps2 == steps + extra
        halted += done
        looping += not done
        with_preamble += r.preamble
    assert (halted, looping, with_preamble) == (120, 180, 226)               # found on 28 November 2026; not vacuous


def test_relabeling_refuses_what_it_cannot_do():
    with pytest.raises(ValueError):                                            # an undefined slot
        bb.hecke_relabel(bb.TuringMachine(1, {(0, 0): bb.Transition(1, R, H)}))
    copiers = {(s, sym): bb.Transition(sym, R, (s + 1) % 30) for s in range(30) for sym in (0, 1)}
    with pytest.raises(ValueError):                                            # 30 copiers; the table holds 24
        bb.hecke_relabel(bb.TuringMachine(30, copiers))


def test_the_windowed_champion_never_halts_on_an_unbounded_tape():
    tm = bb.windowed_champion_3()
    assert bb.is_hecke_compatible(3, tm.transitions)
    assert tm.run(10_000, tape_size=bb.GENUS) == (9, 27, True)                # in the window: "halts" by leaving it
    assert tm.run(100_000) == (33_333, 100_000, False)                        # outside it: one 1 every three steps
    cert = bb.translated_cycle(tm)
    assert cert == bb.TranslatedCycle(start_step=3, period=3, shift=1, direction=1, state=1, window=(1,))
    assert bb.verify_translated_cycle(tm, cert)
    for change in ({"period": 2}, {"state": 2}, {"window": (0,)}, {"shift": 2}, {"start_step": 4}, {"direction": -1},
                   {"period": 0}, {"direction": 0}):
        assert not bb.verify_translated_cycle(tm, dataclasses.replace(cert, **change))
    mirror = bb.TuringMachine(3, {k: bb.Transition(t.write, R if t.move == L else L, t.next_state)
                                  for k, t in tm.transitions.items()})
    assert bb.translated_cycle(mirror) == dataclasses.replace(cert, direction=-1)
    assert all(bb.translated_cycle(bb.classic_champion(n)) is None for n in (2, 3, 4))   # they halt
    assert "CC-73" in bb.__doc__


def test_no_certified_machine_halts_among_a_sample_of_two_state_machines():
    machines = bb._enumerate_all_tms(2)[::9]
    certified = 0
    for m in machines:
        cert = bb.translated_cycle(m, max_steps=80, max_window=6)
        if cert is not None:
            certified += 1
            assert bb.verify_translated_cycle(m, cert)
            assert not m.run(2000)[2]
    assert len(machines) == 2304 and certified == 1209                         # found on 28 November 2026


@pytest.mark.slow
def test_recomputed_champion_and_the_full_two_state_sweep():
    res = bb.bb_genus(3, hecke_constrained=True)
    assert res.bb_value == 9 and res.champion_steps == 27
    assert {k: (t.write, t.move, t.next_state) for k, t in res.champion.transitions.items()} == bb.WINDOWED_CHAMPION_3
    certified = 0
    for m in bb._enumerate_all_tms(2):
        if bb.translated_cycle(m, max_steps=120, max_window=6) is not None:
            certified += 1
            assert not m.run(10_000)[2]
    assert certified == 10_510                                                 # found on 28 November 2026
