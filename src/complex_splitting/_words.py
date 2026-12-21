"""Combinatorial plans for series in the two noncommuting letters A and B."""

from collections.abc import Mapping
from functools import cache
from itertools import product
from types import MappingProxyType

_BITS = str.maketrans("AB", "01")


def word_index(word: str) -> int:
    """Pack a word as a binary 1 followed by its letters (A=0, B=1)."""
    return int("1" + word.translate(_BITS), 2)


@cache
def lyndon_words(order: int) -> tuple[str, ...]:
    """List mixed Lyndon words of odd degrees 3 through order, degree first."""
    words = []
    for degree in range(3, order + 1, 2):
        for middle in product("AB", repeat=degree - 2):
            word = "A" + "".join(middle) + "B"
            if all(word < word[k:] + word[:k] for k in range(1, degree)):
                words.append(word)
    return tuple(words)


@cache
def leading_lyndon_words(order: int) -> tuple[str, ...]:
    """List the Lyndon words of degree ``order + 1`` in lexicographic order."""
    degree = order + 1
    words = []
    for middle in product("AB", repeat=degree - 2):
        word = "A" + "".join(middle) + "B"
        if all(word < word[k:] + word[:k] for k in range(1, degree)):
            words.append(word)
    return tuple(words)


def _is_lyndon(word: str) -> bool:
    return all(word < word[k:] + word[:k] for k in range(1, len(word)))


@cache
def lyndon_bracket(word: str) -> Mapping[str, int]:
    """Expand the Lyndon basis element of a Lyndon word in words (A < B).

    The element is the standard bracketing. A word of length two or more is
    split as ``uv``, with ``v`` its longest proper Lyndon suffix, and its
    element is the commutator of the elements of ``u`` and ``v``.
    """
    if len(word) == 1:
        return MappingProxyType({word: 1})
    right = next(word[k:] for k in range(1, len(word)) if _is_lyndon(word[k:]))
    left = word[: len(word) - len(right)]
    expansion: dict[str, int] = {}
    for u, cu in lyndon_bracket(left).items():
        for v, cv in lyndon_bracket(right).items():
            expansion[u + v] = expansion.get(u + v, 0) + cu * cv
            expansion[v + u] = expansion.get(v + u, 0) - cu * cv
    return MappingProxyType({key: value for key, value in expansion.items() if value})


@cache
def leading_lyndon_basis(order: int) -> tuple[tuple[tuple[int, int], ...], ...]:
    """Relate the leading Lyndon word errors to the Lyndon basis coefficients.

    Entry ``i`` lists the pairs ``(j, t)`` with ``j < i``, where ``t`` is the
    coefficient of the ``i``-th word of ``leading_lyndon_words(order)`` in the
    basis element of the ``j``-th. The error of word ``i`` is its basis
    coefficient plus ``t`` times basis coefficient ``j``, summed over the
    pairs, so the coefficients follow by forward substitution.
    """
    words = leading_lyndon_words(order)
    return tuple(
        tuple(
            (j, lyndon_bracket(words[j])[word])
            for j in range(i)
            if word in lyndon_bracket(words[j])
        )
        for i, word in enumerate(words)
    )


def count_order_conditions(order: int) -> int:
    """Count the odd Lyndon conditions above degree one without listing words."""
    primitive_counts = {1: 2}
    total = 0
    for degree in range(3, order + 1, 2):
        # Binary words of length d consist of repetitions of a primitive word
        # whose length divides d. Each primitive rotation class gives one Lyndon word.
        repeated = sum(size for shorter, size in primitive_counts.items() if degree % shorter == 0)
        primitive_counts[degree] = (1 << degree) - repeated
        total += primitive_counts[degree] // degree
    return total


@cache
def append_terms(order: int, letter: str) -> tuple[tuple[int, tuple[tuple[int, int], ...]], ...]:
    """Plan the nonconstant terms for right multiplication by exp(c*letter).

    Each entry contains a destination index and (prefix index, power) pairs.
    Descending destination order permits in-place updates, as each prefix is
    shorter than its destination word.
    """
    bit = int(letter == "B")
    plan = []
    for destination in range((1 << (order + 1)) - 2 + bit, 1, -2):
        prefix = destination
        terms = []
        while prefix > 1 and (prefix & 1) == bit:
            prefix >>= 1
            terms.append((prefix, len(terms) + 1))
        plan.append((destination, tuple(terms)))
    return tuple(plan)


def derivative_splits(word: str) -> tuple[tuple[int, int], ...]:
    """Give prefix and reversed-suffix indices at every occurrence of B."""
    return tuple(
        (word_index(word[:i]), word_index(word[i + 1 :][::-1]))
        for i, letter in enumerate(word)
        if letter == "B"
    )
