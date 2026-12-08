# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Unit tests for the internalized typed base class ``varcode.collection.Collection``."""

from __future__ import annotations

from pathlib import Path
import pickle
import subprocess
import sys

import pytest

from varcode import EffectCollection, Variant, VariantCollection
from varcode.collection import Collection


def _neg(x: int) -> int:
    return -x


class _SubCollection(Collection[int]):
    pass


class _ExtraArgCollection(Collection[int]):
    def __init__(self, elements, extra=1):
        super().__init__(elements)
        self.extra = extra


def test_collection_init_distinct_sort_and_sources():
    gen = (x for x in [3, 1, 2, 1])
    coll = Collection(gen, distinct=True, sort_key=_neg, sources=Path("a.vcf"))
    assert coll.elements == [3, 2, 1]
    assert list(coll) == [3, 2, 1]
    assert len(coll) == 3
    assert coll[0] == 3
    assert coll[:2] == [3, 2]
    assert not isinstance(coll[:2], Collection)
    assert coll.sources == {"a.vcf"}
    assert coll.source == "a.vcf"
    assert coll.path == "a.vcf"

    # String and iterable sources are copied into independent sets.
    s_coll = Collection([1], sources="one.vcf")
    assert s_coll.sources == {"one.vcf"}
    src_list = ["a.vcf", "b.vcf"]
    m_coll = Collection([1], sources=src_list)
    src_list.append("c.vcf")
    assert m_coll.sources == {"a.vcf", "b.vcf"}


def test_collection_source_errors():
    with pytest.raises(ValueError, match="No source"):
        _ = Collection([1]).source
    with pytest.raises(ValueError, match="Multiple sources"):
        _ = Collection([1], sources=["a.vcf", "b.vcf"]).source


def test_collection_string_formatting():
    coll = Collection([1, 2, 3], sources=["b.vcf", "a.vcf"])
    assert coll.short_string() == "<Collection from 'a.vcf,b.vcf' with 3 elements>"
    assert coll.to_string(limit=2) == (
        "<Collection from 'a.vcf,b.vcf' with 3 elements>\n"
        "  -- 1\n"
        "  -- 2\n"
        "  ... and 1 more"
    )
    assert coll.to_string() == (
        "<Collection from 'a.vcf,b.vcf' with 3 elements>\n"
        "  -- 1\n"
        "  -- 2\n"
        "  -- 3"
    )
    assert str(coll) == coll.to_string(limit=50)
    with pytest.raises(ValueError, match="limit must not be negative"):
        coll.to_string(limit=-1)


def test_collection_equality_and_hashing():
    a = Collection(list(range(20)), sources="x.vcf")
    b = Collection(list(range(20)), sources="x.vcf")
    c = Collection(list(range(20)), sources="y.vcf")
    assert a == a
    assert a == b
    assert hash(a) == hash(b)
    assert a != c
    assert a != list(range(20))
    assert a != _SubCollection(list(range(20)), sources="x.vcf")

    # Nested collections and unhashable elements remain hashable.
    nested = Collection([Collection([1, 2]), Collection([3])])
    assert isinstance(hash(nested), int)
    unhashable = Collection([{"a": 1}, {"b": 2}])
    assert isinstance(hash(unhashable), int)


def test_collection_filter_groupby_and_thresholds():
    coll = _SubCollection([1, 2, 3, 4], sources="s.vcf")

    filtered = coll.filter(lambda x: x % 2 == 0)
    assert isinstance(filtered, _SubCollection)
    assert filtered.elements == [2, 4]
    assert filtered.sources == {"s.vcf"}

    grouped = coll.groupby(lambda x: x % 2)
    assert set(grouped) == {0, 1}
    assert isinstance(grouped[0], _SubCollection)
    assert grouped[0].elements == [2, 4]
    assert grouped[1].elements == [1, 3]

    multi = coll.multi_groupby(lambda x: (x % 2, "all"))
    assert set(multi) == {0, 1, "all"}
    assert multi["all"].elements == [1, 2, 3, 4]

    above = coll.filter_above_threshold(lambda x: x, {1: 0.5, 2: 2.0, 4: 3.0}, 1.0)
    assert isinstance(above, _SubCollection)
    assert above.elements == [2, 4]

    any_above = coll.filter_any_above_threshold(
        lambda x: (x, x * 10),
        {10: 5.0, 3: 2.0},
        threshold=1.5,
    )
    assert any_above.elements == [1, 3]


def test_collection_serialization_and_lambda_sort_key_guard():
    coll = Collection([3, 1, 2], distinct=True, sort_key=_neg, sources="a.vcf")
    rebuilt = Collection.from_dict(coll.to_dict())
    assert rebuilt == coll
    assert Collection.from_json(coll.to_json()) == coll
    assert pickle.loads(pickle.dumps(coll)) == coll

    with pytest.raises(ValueError, match="must define its own to_dict"):
        _ExtraArgCollection([1, 2]).to_dict()

    lambda_coll = Collection([3, 1, 2], sort_key=lambda x: -x)
    with pytest.raises(ValueError, match="Can't save Collection as JSON"):
        lambda_coll.to_json()


def test_effect_collection_clone_preserves_unsorted_order():
    v1 = Variant("7", 117559590, "A", "G", genome="GRCh38")
    effects = list(v1.effects())
    assert len(effects) > 1
    reversed_effects = list(reversed(effects))
    unsorted = EffectCollection(reversed_effects, sort_key=False, annotator="dna")
    assert unsorted.sort_key is None
    assert list(unsorted) == reversed_effects

    cloned = unsorted.clone_with_new_elements(reversed_effects)
    assert cloned.sort_key is None
    assert list(cloned) == reversed_effects
    assert cloned.annotator == "dna"


def test_varcode_does_not_import_sercol():
    assert issubclass(VariantCollection, Collection)
    assert issubclass(EffectCollection, Collection)
    result = subprocess.run(
        [
            sys.executable,
            "-c",
            (
                "import sys, varcode; "
                "vc = varcode.VariantCollection([]); "
                "ec = varcode.EffectCollection([]); "
                "assert 'sercol' not in sys.modules, list(sys.modules)"
            ),
        ],
        capture_output=True,
        text=True,
        check=True,
    )
    assert result.returncode == 0
