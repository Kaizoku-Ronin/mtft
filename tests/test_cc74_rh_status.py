"""CC-74 and CC-75 (mtft.rh_status): the RH upgrades of the project's register applied to the package's statements, append-only."""
import importlib

from mtft import rh_status as R


def _doc(m):
    return " ".join((importlib.import_module(m).__doc__ or "").split())


def test_every_named_module_carries_its_note():
    c = R.check_package()
    assert c and all(c.values()), c


def test_the_register_is_complete():
    assert [u["id"] for u in R.upgrades()] == [f"A{k}" for k in range(1, 11)]
    assert [c["id"] for c in R.conditional()] == ["C1", "C2", "C3", "C4"]
    assert {u["id"] for u in R.upgrades() if u["module"] is None} == {"A6", "A8"}          # they live in the manuscripts
    assert len(R.manuscripts()) == 4 and set(R.corrections()) == {"CC-74", "CC-75"}
    assert R.TAG_RH != R.TAG_GRH and "not covered" in R.TAG_GRH and "certified 21 Nov 2026" in R.TAG_RH


def test_the_old_text_stays():
    assert "RH ⟺ limsup_{y→0⁺} |𝒟(y)| < ∞" in _doc("mtft.riemann")
    assert "vanishes in −1 < Re β < −1/2 ⟺ RH" in _doc("mtft.marked_gas")
    assert "conditionally on GRH in general" in _doc("mtft.maass.trace")
    assert "<=> GRH(chi)" in _doc("mtft.lchannels")


def test_grh_items_carry_the_grh_tag_and_gl2_stays_open():
    grh = " ".join(R.TAG_GRH.split())
    assert grh in _doc("mtft.lchannels") and grh in _doc("mtft.weil")
    assert "GL(2)" in _doc("mtft.gl2_peel") and "open" in _doc("mtft.gl2_peel")
    from mtft.arithmetic_machine import PRIMITIVE_CLASSIFICATIONS
    entry = PRIMITIVE_CLASSIFICATIONS["mobius_inversion"].standard_class
    assert entry.startswith("P for finite n; open for ℕ (Riemann Hypothesis)") and "CC-74" in entry
