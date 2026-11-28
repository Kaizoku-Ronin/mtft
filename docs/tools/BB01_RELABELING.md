# BB-01 — perspective or compaction: the Hecke rule relabels, the genus window compacts (correction CC-73, 2026-11-28)

Module `mtft.busy_beaver`, §9b; tests `tests/test_cc73_busy_beaver_relabel.py`. From the project note
`claude/bb/BB_Perspective_vs_Compaction_20261123.md` (23 November 2026) and its two scripts. Off the puzzle map.

The module's hierarchy BB_Fatou ≤ BB_g ≤ BB_Hecke ≤ BB names two restrictions of the busy beaver function. They are of two kinds.

**The Hecke sign rule is a relabeling.** It fixes the write symbols of a state's two slots by the signs of two Hecke traces and leaves
moves and next states free. A state has one of four write types (eraser, filler, copier, flipper), and among the first 100 Hecke states
29, 32, 24 and 25 can act as each. So any machine embeds in a Hecke-compatible one: each state goes to an unused Hecke state of its
type, and when the start state does not fit Hecke state 0 a two-step preamble is prepended. `hecke_relabel` does this.

| machine | plain: steps, ones | relabeled: Hecke states, steps, ones |
|---|---|---|
| BB(2)'s champion | 6, 4 | 6, 8, 4 |
| the three-state ones champion | 14, 6 | 7, 16, 6 |
| BB(4)'s champion | 107, 13 | 10, 109, 13 |

Any n-state machine fits in `relabel_states_needed(n)` Hecke states: 9, 15, 27, 28, 45, 89 for n = 2, 3, 4, 5, 10, 20. Hence
BB_Hecke(m(n)) ≥ S(n) + 2, and on the unbounded tape BB_Hecke is as uncomputable as BB. Status: proved for n ≤ 20, inside the
200-trace table; a conjecture beyond it, because it needs every write type to keep recurring among the traces.

**The genus window is a compaction.** Inside 13 cells an n-state machine has at most n·13·2¹³ configurations, so halting is decidable
and BB_g is computable. The window also changes what halting means: leaving it counts. `bb_genus(3)`'s Hecke champion, 9 ones in 27
steps, never halts on an unbounded tape. `translated_cycle` finds the certificate (from step 3 on: state 1 on a blank cell with a 1
behind it; three steps later the same, one cell to the right) and `verify_translated_cycle` checks it symbolically. So 9 is a windowed
value and not a busy beaver number; Σ(3) is 6.

**New, beyond the note:** `translated_cycle` is a general decider for machines that repeat a finite pattern while moving along the
tape. Of the 20,736 two-state machines it certifies 10,510 within 120 steps, and none of those halts within 10⁴ steps. `None` from it
decides nothing: in-place loops, bouncers and counters are not covered.

**What changed in the module:** the docstring's hierarchy lines stand as written, with CC-73 appended. No value the module computes
has changed. Every value it computes is windowed; BB_Hecke on the unbounded tape is computed nowhere.

Not claimed: any statement about BB_Fatou. The note names the Fatou certificate as the candidate for a restriction that neither relabels
states nor redefines halting; that is open.
