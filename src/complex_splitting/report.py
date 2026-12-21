"""Console progress and diagnostics for searches."""

from __future__ import annotations

import sys
import time
from dataclasses import dataclass
from typing import TYPE_CHECKING

from mpmath import mp, nstr

from .model import Formula
from .precision import _word_diagnostics

if TYPE_CHECKING:
    from .search import SearchResult


@dataclass(frozen=True)
class FormulaDiagnostics:
    """Full-sequence norms and word errors measured at ``dps`` working digits.

    ``b_l1`` and ``b_l2`` are norms of the B coefficients, and
    ``imag_b_l1`` is the L1 norm of their imaginary parts.
    ``residual_linf`` is the largest word error over degrees 1 through
    ``order``, the residual of the order conditions. The ``leading_`` fields
    are norms of the leading error, at degree ``order + 1``.
    ``leading_word_l1`` and ``leading_word_l2`` are norms of its coefficients
    in the word basis, and ``leading_lyndon_l1`` and ``leading_lyndon_l2``
    are norms of the coefficients of the Lie polynomial matching its
    Lyndon words. This reconstructs the full degree when all lower
    order conditions hold exactly. Otherwise it is a projection.
    ``leading_word_l1`` is the leading-error indicator of the paper.
    """

    dps: int
    b_l1: mp.mpf
    b_l2: mp.mpf
    imag_b_l1: mp.mpf
    residual_linf: mp.mpf
    leading_word_l1: mp.mpf
    leading_word_l2: mp.mpf
    leading_lyndon_l1: mp.mpf
    leading_lyndon_l2: mp.mpf


def formula_diagnostics(formula: Formula, *, dps: int = 80) -> FormulaDiagnostics:
    """Evaluate the stored coefficients and all words through degree ``order + 1``.

    The leading errors are the sum of the absolute values (l1) and the
    Euclidean norm (l2) of the degree ``order + 1`` error coefficients, in the
    word basis and after projection onto the Lyndon basis. The maximum word error covers degrees
    1 through the target order.
    """
    ctx, errors, leading = _word_diagnostics(formula, dps)
    assert leading is not None
    b = formula.b_values(ctx)
    return FormulaDiagnostics(
        dps=ctx.dps,
        b_l1=ctx.fsum(abs(value) for value in b),
        b_l2=ctx.sqrt(ctx.fsum(abs(value) ** 2 for value in b)),
        imag_b_l1=ctx.fsum(abs(value.imag) for value in b),
        residual_linf=max(errors[: formula.order]),
        leading_word_l1=leading.word_l1,
        leading_word_l2=leading.word_l2,
        leading_lyndon_l1=leading.lyndon_l1,
        leading_lyndon_l2=leading.lyndon_l2,
    )


def _duration(seconds: float) -> str:
    minutes, seconds = divmod(int(seconds), 60)
    hours, minutes = divmod(minutes, 60)
    if hours:
        return f"{hours}h{minutes:02d}m"
    return f"{minutes}m{seconds:02d}s" if minutes else f"{seconds}s"


class ProgressReporter:
    """Write a short status line to stderr at most once per ``interval`` seconds.

    ``attempts=0`` means the search has no start limit, so no total or
    time estimate is shown.
    """

    def __init__(
        self,
        order: int,
        m: int,
        attempts: int,
        interval: float,
        *,
        free_coefficients: int,
        order_conditions: int,
    ) -> None:
        self.attempts = attempts
        self.interval = interval
        self.start = self.last = time.monotonic()
        limit = f"maximum starts {attempts}" if attempts else "no limit on starts"
        print(
            f"Searching for an order-{order} formula with m={m} ({limit})\n"
            f"  {free_coefficients} free complex coefficients, "
            f"{order_conditions} complex order conditions",
            file=sys.stderr,
            flush=True,
        )

    def __call__(self, done: int, best: SearchResult) -> None:
        now = time.monotonic()
        if now - self.last < self.interval:
            return
        self.last = now
        elapsed = now - self.start
        if self.attempts:
            starts = f"{done}/{self.attempts} starts done"
            eta = f", up to ~{_duration(elapsed / done * (self.attempts - done))} left"
        else:
            starts = f"{done} starts done"
            eta = ""
        print(
            f"  {starts}, best {best.residual_label} {best.residual:.2e}, "
            f"{_duration(elapsed)} elapsed{eta}",
            file=sys.stderr,
            flush=True,
        )


def print_diagnostics(formula: Formula, dps: int = 80) -> None:
    """Print the coefficient norms and the word errors."""
    result = formula_diagnostics(formula, dps=dps)
    print("Diagnostics")
    print(f"  1-norm of b = {nstr(result.b_l1, 10)}")
    print(f"  2-norm of b = {nstr(result.b_l2, 10)}")
    print(f"  1-norm of Im(b) = {nstr(result.imag_b_l1, 10)}")
    print(f"  Maximum word error through order {formula.order} = {nstr(result.residual_linf, 10)}")
    print(f"  Leading word L1 error = {nstr(result.leading_word_l1, 10)}")
    print(f"  Leading word L2 error = {nstr(result.leading_word_l2, 10)}")
    print(f"  Leading Lyndon basis L1 error = {nstr(result.leading_lyndon_l1, 10)}")
    print(f"  Leading Lyndon basis L2 error = {nstr(result.leading_lyndon_l2, 10)}")
