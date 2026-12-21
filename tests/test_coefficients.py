"""Verify the archived examples and the coefficient file format."""

import json
import re
from math import factorial
from pathlib import Path

import pytest
from mpmath import mp

from complex_splitting import Formula, load_formula, save_formula, verify
from complex_splitting._words import leading_lyndon_words, lyndon_bracket, word_index
from complex_splitting.precision import _lyndon_basis_coefficients, _product_series

COEFFICIENTS = Path(__file__).resolve().parents[1] / "coefficients"
ARCHIVED = [
    (4, 4, "", 1),
    (6, 16, "", 1114),
    (6, 16, "_minl1", 27),
    (8, 52, "", 1255579),
    (8, 52, "_minl1", 91291490),
    (10, 164, "", 1342945),
    (10, 164, "_minl1", 738222),
]
DIAGNOSTICS = [
    "dps",
    "b_l1",
    "b_l2",
    "imag_b_l1",
    "residual_linf",
    "leading_word_l1",
    "leading_word_l2",
    "leading_lyndon_l1",
    "leading_lyndon_l2",
]


@pytest.mark.parametrize(("order", "m", "suffix", "seed"), ARCHIVED)
def test_archived_example_is_verified(order, m, suffix, seed):
    path = COEFFICIENTS / f"order{order}_m{m}{suffix}.json"
    formula = load_formula(path)
    assert json.loads(path.read_text(encoding="utf-8"))["seed"] == seed

    assert formula.order == order
    assert formula.m == m
    assert formula.a == (f"1/{m}",) * m
    assert len(formula.b) == m + 1
    assert formula.b == formula.b[::-1]
    report = verify(formula, dps=88, tolerance="1e-63")
    assert report.passed, f"{path.name} failed verification: {report.max_residual}"


@pytest.mark.parametrize(("order", "m", "suffix", "seed"), ARCHIVED)
def test_archived_diagnostics_match_the_stored_coefficients(tmp_path, order, m, suffix, seed):
    path = COEFFICIENTS / f"order{order}_m{m}{suffix}.json"
    archived = json.loads(path.read_text(encoding="utf-8"))
    destination = tmp_path / path.name

    save_formula(load_formula(path), destination, dps=archived["diagnostics"]["dps"], seed=seed)

    assert list(archived["diagnostics"]) == DIAGNOSTICS
    assert json.loads(destination.read_text(encoding="utf-8")) == archived


@pytest.mark.parametrize(
    ("order", "m", "indicator"),
    [(4, 4, "1.786e-2"), (6, 16, "2.113e-5"), (8, 52, "1.651e-9"), (10, 164, "1.228e-12")],
)
def test_default_selections_record_the_leading_error_indicators_of_the_paper(order, m, indicator):
    path = COEFFICIENTS / f"order{order}_m{m}.json"
    stored = json.loads(path.read_text(encoding="utf-8"))["diagnostics"]

    assert format(float(stored["leading_word_l1"]), ".3e") == format(float(indicator), ".3e")


@pytest.mark.parametrize("m", [2, 3])
def test_mirroring_respects_a_factor_parity(m):
    outer = ("0.2", "0.1")
    middle = ("0.3", "-0.1")
    formula = Formula(2, m, (outer, middle))

    assert formula.b == (outer,) + (middle,) * (m - 1) + (outer,)


def test_round_trip_preserves_coefficient_strings(tmp_path):
    formula = Formula(2, 2, (("1/3", "-1.45000E-13"), ("0.333000", "+0.00")))
    destination = tmp_path / "coefficients.json"

    save_formula(formula, destination)

    record = json.loads(destination.read_text(encoding="utf-8"))
    assert record.pop("diagnostics")["dps"] == 80
    assert record == {
        "order": 2,
        "m": 2,
        "free_complex_coefficients": 1,
        "complex_order_conditions": 0,
        "b_half": [list(pair) for pair in formula.b_half],
    }
    assert load_formula(destination) == formula


def test_binary_float_is_rejected_in_exact_json(tmp_path):
    source = tmp_path / "coefficients.json"
    source.write_text('{"order": 2, "m": 1, "b_half": [[0.5, "0"]]}', encoding="utf-8")

    with pytest.raises(ValueError, match="strings"):
        load_formula(source)


@pytest.mark.parametrize(
    ("record", "missing_field"),
    [
        ({"order": 2, "stages": 1, "b_half": [["1/2", "0"]]}, "m"),
        ({"summary": {"order": 2, "m": 1, "b_independent": [["1/2", "0"]]}}, "order"),
    ],
)
def test_load_requires_canonical_fields(tmp_path, record, missing_field):
    source = tmp_path / "coefficients.json"
    source.write_text(json.dumps(record), encoding="utf-8")

    with pytest.raises(ValueError, match=f"missing coefficient field '{missing_field}'"):
        load_formula(source)


def test_saved_diagnostics_match_strang_formula(tmp_path):
    formula = Formula(2, 1, (("1/2", "0"),))
    destination = tmp_path / "strang.json"

    result = save_formula(formula, destination)

    stored = json.loads(destination.read_text(encoding="utf-8"))["diagnostics"]
    ctx = mp.clone()
    ctx.dps = stored["dps"]
    assert result is not None
    assert result.b_l1 == 1
    assert list(stored) == DIAGNOSTICS
    assert stored["dps"] == 80
    assert stored["b_l1"] == "1.0e+0"
    assert stored["imag_b_l1"] == "0.0e+0"
    assert all(
        re.fullmatch(r"-?\d\.\d{1,15}e[+-]\d+", value)
        for name, value in stored.items()
        if name != "dps"
    )
    assert ctx.mpf(stored["b_l1"]) == ctx.one
    assert ctx.almosteq(ctx.mpf(stored["b_l2"]), ctx.sqrt(ctx.one / 2), rel_eps=1e-15)
    assert ctx.mpf(stored["residual_linf"]) == ctx.zero
    # Among the eight words, ABA has error -1/6, AAB, BAA and BAB have 1/12,
    # ABB and BBA have -1/24, and the pure words have zero error. The error is
    # [A,[A,B]]/12 - [[A,B],B]/24, so its Lyndon basis coefficients equal the
    # errors of the Lyndon words AAB and ABB.
    assert ctx.mpf(stored["leading_word_l1"]) == ctx.one / 2
    assert ctx.almosteq(
        ctx.mpf(stored["leading_word_l2"]), ctx.sqrt(ctx.mpf(5) / 96), rel_eps=1e-15
    )
    assert ctx.mpf(stored["leading_lyndon_l1"]) == ctx.one / 8
    assert ctx.almosteq(ctx.mpf(stored["leading_lyndon_l2"]), ctx.sqrt(5) / 24, rel_eps=1e-15)


def test_lyndon_basis_coefficients_rebuild_every_leading_word_error():
    formula = load_formula(COEFFICIENTS / "order4_m4.json")
    ctx = mp.clone()
    ctx.dps = 60
    degree = formula.order + 1
    start = 1 << degree
    series, _, _ = _product_series(ctx, degree, formula.m, formula.b_values(ctx))
    errors = [value - ctx.one / factorial(degree) for value in series[start : 2 * start]]

    coefficients = _lyndon_basis_coefficients(ctx, formula.order, errors, start)

    rebuilt = [ctx.mpc(0)] * start
    for word, coefficient in zip(leading_lyndon_words(formula.order), coefficients, strict=True):
        for other, multiple in lyndon_bracket(word).items():
            rebuilt[word_index(other) - start] += multiple * coefficient
    assert max(abs(new - old) for new, old in zip(rebuilt, errors, strict=True)) < 1e-55
    # Beyond degree 3 the Lyndon word errors and the basis coefficients differ.
    words = leading_lyndon_words(formula.order)
    lyndon_errors = [errors[word_index(word) - start] for word in words]
    pairs = zip(lyndon_errors, coefficients, strict=True)
    assert not all(ctx.almosteq(error, value, rel_eps=1e-6) for error, value in pairs)


def test_saved_diagnostics_preserve_small_exponents(tmp_path):
    formula = Formula(2, 1, (("1/2", "1e-400"),))
    destination = tmp_path / "coefficients.json"

    save_formula(formula, destination)

    stored = json.loads(destination.read_text(encoding="utf-8"))["diagnostics"]
    assert stored["imag_b_l1"] == "2.0e-400"


def test_checkpoint_can_omit_diagnostics(tmp_path):
    formula = Formula(2, 1, (("1/2", "0"),))
    destination = tmp_path / "checkpoint.json"

    assert save_formula(formula, destination, include_diagnostics=False) is None
    record = json.loads(destination.read_text(encoding="utf-8"))
    assert "diagnostics" not in record
    assert record["free_complex_coefficients"] == 0
    assert record["complex_order_conditions"] == 0
    assert load_formula(destination) == formula
