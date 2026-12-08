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

"""Typed base collection class with grouping, filtering, and serialization."""

from __future__ import annotations

from collections import defaultdict
from collections.abc import Callable, Iterable, Iterator, Mapping, Sequence
import inspect
import os
from typing import Any, Generic, Self, TypeVar, overload

import serializable

_T = TypeVar("_T")
_Key = TypeVar("_Key")

_HASHED_ELEMENTS_PER_END = 4


class Collection(serializable.Serializable, Generic[_T]):
    """Ordered collection base class with grouping, filtering, and source tracking."""

    elements: list[_T]
    distinct: bool
    sort_key: Callable[[_T], Any] | None
    sources: set[str]

    def __init__(
            self,
            elements: Iterable[_T],
            distinct: bool = False,
            sort_key: Callable[[_T], Any] | None = None,
            sources: Iterable[str] | str | os.PathLike[str] | None = None,
    ) -> None:
        """
        Parameters
        ----------
        elements : iterable
            Elements of any class compatible with ``sort_key``. Copied into a
            new list so generators are accepted and later mutations to the
            caller's container do not affect this collection.
        distinct : bool, default False
            Keep only the first occurrence of each element (elements must be
            hashable) or allow duplicates.
        sort_key : callable or None, optional
            Function mapping each element to a sort criterion.
        sources : iterable of str, str, path-like, or None, optional
            Source identifiers (e.g. VCF/MAF paths) from which this collection
            was generated. Copied into a new set; a single string or path
            becomes a one-element set and ``None`` becomes an empty set.
        """
        self.distinct = distinct
        if distinct:
            element_list = list(dict.fromkeys(elements))
        else:
            element_list = list(elements)
        self.sort_key = sort_key
        if self.sort_key is not None:
            element_list = sorted(element_list, key=self.sort_key)
        self.elements = element_list
        if sources is None:
            source_set: set[str] = set()
        elif isinstance(sources, os.PathLike):
            source_set = {os.fspath(sources)}
        elif isinstance(sources, str):
            source_set = {sources}
        else:
            source_set = set(sources)
        self.sources = source_set

    def to_dict(self) -> dict[str, Any]:
        """Return constructor arguments needed to rebuild this collection.

        Raises
        ------
        ValueError
            If a subclass constructor takes different parameters than
            :class:`Collection` without defining its own ``to_dict()``.
        """
        state = dict(
            elements=self.elements,
            distinct=self.distinct,
            sort_key=self.sort_key,
            sources=self.sources,
        )
        if set(inspect.signature(type(self)).parameters) != set(state):
            raise ValueError(
                "%s takes different constructor arguments than Collection, "
                "so it must define its own to_dict()" % type(self).__name__
            )
        return state

    def to_json(self) -> str:
        """Return a JSON string representation of this collection.

        Raises
        ------
        ValueError
            If ``sort_key`` is a lambda or nested function that cannot be
            looked up by module and qualified name when deserializing.
        """
        sort_key = self.sort_key
        if inspect.isroutine(sort_key):
            qualified_name = getattr(sort_key, "__qualname__", None)
            module_name = getattr(sort_key, "__module__", None)
            if qualified_name is None or module_name is None or "<" in qualified_name:
                raise ValueError(
                    "Can't save %s as JSON: its sort_key %r can't be looked up "
                    "by name when loading. Use a function defined at the top "
                    "level of a module instead of a lambda or nested "
                    "function." % (type(self).__name__, sort_key)
                )
        return super().to_json()

    def clone_with_new_elements(self, new_elements: Iterable[_T]) -> Self:
        """Create another collection of the same class with new elements."""
        return self.__class__(
            new_elements,
            distinct=self.distinct,
            sort_key=self.sort_key,
            sources=self.sources,
        )

    @property
    def source(self) -> str:
        """Return the single source name for a collection if unique.

        Raises
        ------
        ValueError
            If the collection has zero or multiple sources.
        """
        if len(self.sources) == 0:
            raise ValueError(
                "No source associated with %s" % self.__class__.__name__
            )
        if len(self.sources) > 1:
            raise ValueError(
                "Multiple sources for %s" % self.__class__.__name__
            )
        return next(iter(self.sources))

    @property
    def path(self) -> str:
        """Alias for :attr:`source`, kept for backward compatibility."""
        return self.source

    def short_string(self) -> str:
        """Compact summary showing class name, sorted sources, and count."""
        source_str = ""
        if self.sources:
            source_str = " from '%s'" % ",".join(
                sorted(str(source) for source in self.sources)
            )
        return "<%s%s with %d elements>" % (
            self.__class__.__name__,
            source_str,
            len(self),
        )

    def to_string(self, limit: int | None = None) -> str:
        """Format the collection header and up to ``limit`` elements.

        Raises
        ------
        ValueError
            When ``limit`` is negative.
        """
        if limit is not None and limit < 0:
            raise ValueError("limit must not be negative, got %r" % (limit,))
        lines = [self.short_string()]
        lines.extend(
            "  -- %s" % (element,)
            for element in self.elements[:limit]
        )
        if limit is not None and len(self) > limit:
            lines.append("  ... and %d more" % (len(self) - limit))
        return "\n".join(lines)

    def __str__(self) -> str:
        return self.to_string(limit=50)

    def __len__(self) -> int:
        return len(self.elements)

    def __iter__(self) -> Iterator[_T]:
        return iter(self.elements)

    @overload
    def __getitem__(self, idx: int) -> _T: ...

    @overload
    def __getitem__(self, idx: slice) -> Sequence[_T]: ...

    def __getitem__(self, idx: int | slice) -> _T | Sequence[_T]:
        """Index an element or slice the underlying sequence (not a collection)."""
        return self.elements[idx]

    def __hash__(self) -> int:
        elements = self.elements
        count = len(elements)
        if count > 2 * _HASHED_ELEMENTS_PER_END:
            elements = [
                *elements[:_HASHED_ELEMENTS_PER_END],
                *elements[-_HASHED_ELEMENTS_PER_END:],
            ]
        sampled = tuple(
            (element.__class__, len(element))
            if isinstance(element, Collection)
            else element
            for element in elements
        )
        try:
            return hash((self.__class__, count, sampled))
        except TypeError:
            return hash((self.__class__, count))

    def __eq__(self, other: object) -> bool:
        if self is other:
            return True
        if not isinstance(other, Collection):
            return False
        return (
            self.__class__ == other.__class__
            and len(self) == len(other)
            and self.sources == other.sources
            and all(x == y for x, y in zip(self, other))
        )

    def filter(self, filter_fn: Callable[[_T], Any]) -> Self:
        """Keep elements for which ``filter_fn`` returns a truthy value."""
        return self.clone_with_new_elements([
            element
            for element in self.elements
            if filter_fn(element)
        ])

    def groupby(self, key_fn: Callable[[_T], _Key]) -> dict[_Key, Self]:
        """Group elements into cloned collections keyed by ``key_fn(element)``."""
        result_dict: dict[_Key, list[_T]] = defaultdict(list)
        for element in self:
            result_dict[key_fn(element)].append(element)
        return {
            key: self.clone_with_new_elements(elements)
            for key, elements in result_dict.items()
        }

    def multi_groupby(
            self,
            key_fn: Callable[[_T], Iterable[_Key]],
    ) -> dict[_Key, Self]:
        """Group elements into cloned collections for every key yielded by ``key_fn``."""
        result_dict: dict[_Key, list[_T]] = defaultdict(list)
        for element in self:
            for key in key_fn(element):
                result_dict[key].append(element)
        return {
            key: self.clone_with_new_elements(elements)
            for key, elements in result_dict.items()
        }

    def filter_above_threshold(
            self,
            key_fn: Callable[[_T], Any],
            value_dict: Mapping[Any, float],
            threshold: float,
            default_value: float = 0.0,
    ) -> Self:
        """Keep elements whose ``value_dict[key_fn(element)]`` exceeds ``threshold``."""
        return self.filter(
            lambda element: value_dict.get(key_fn(element), default_value) > threshold
        )

    def filter_any_above_threshold(
            self,
            multi_key_fn: Callable[[_T], Iterable[Any]],
            value_dict: Mapping[Any, float],
            threshold: float,
            default_value: float = 0.0,
    ) -> Self:
        """Keep elements where any key from ``multi_key_fn(element)`` exceeds ``threshold``."""
        return self.filter(
            lambda element: any(
                value_dict.get(key, default_value) > threshold
                for key in multi_key_fn(element)
            )
        )
