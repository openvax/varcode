"""Compatibility of the public cap type and pickles produced by Varcode 13.3.0."""

from pathlib import Path
import subprocess
import sys

import pytest

from varcode import HypothesisLimit, PhasePartition, Unresolved, effect_from_json


def test_legacy_cap_constructor_and_type_check():
    phase = PhasePartition()
    positional = HypothesisLimit(None, None, 8, phase)
    keyword = HypothesisLimit(None, None, max_hypotheses=8, phase=phase)
    assert type(positional) is type(keyword) is Unresolved
    assert positional == keyword == effect_from_json(positional.to_json())
    assert isinstance(positional, HypothesisLimit)
    assert positional.short_description == "unresolved-hypothesis-limit"
    assert positional.max_hypotheses == 8
    assert positional.phase is phase
    ordinary = Unresolved(None, None, "germline_composition")
    assert not isinstance(ordinary, HypothesisLimit)
    assert not hasattr(ordinary, "phase")


@pytest.mark.parametrize("name", ["flat", "graph", "phase"])
def test_read_actual_13_3_pickle_in_fresh_interpreter(name):
    # These archives were written under 13.3.0 using serializable 1.7.0.
    # Importing Varcode in the reader before pickle.load would mask #790.
    archive = Path(__file__).parent / "fixtures" / "varcode-13.3" / (name + ".pickle.gz")
    subprocess.run([sys.executable, "-c", """
import gzip, pickle, sys
with gzip.open(sys.argv[1], "rb") as f:
    restored = pickle.load(f)
from varcode import HypothesisLimit, PhasePartition, Unresolved, effect_from_json
if sys.argv[2] == "phase":
    phase = restored
else:
    assert type(restored) is Unresolved and isinstance(restored, HypothesisLimit)
    assert restored.details["max_hypotheses"] == restored.max_hypotheses == 1
    assert restored.reference_effect.short_description == "p.L159M"
    assert effect_from_json(restored.to_json()) == restored
    if sys.argv[2] == "graph":
        assert restored.variants == (restored.variant,)
    phase = restored.details["phase"]
assert isinstance(phase, PhasePartition)
assert [v.start for v in phase.unphased] == [117531101]
""", str(archive), name], check=True)
