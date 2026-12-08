"""Test ProtParam analysis with synthetic sequences."""

import pandas as pd
import pytest

from src import protein_analysis
from src.protein_analysis import analyze_dataframe, analyze_protein

STANDARD_AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"


def test_composition_matches_the_input():
    sequence = STANDARD_AMINO_ACIDS + "CCFW"
    result = analyze_protein(sequence)
    counts = result["amino_acid_counts"]
    frequencies = result["amino_acid_frequencies"]

    assert result["calculated_length"] == len(sequence)
    assert set(counts) == set(frequencies) == set(STANDARD_AMINO_ACIDS)
    assert sum(counts.values()) == len(sequence)
    assert sum(frequencies.values()) == pytest.approx(1.0)
    for residue in STANDARD_AMINO_ACIDS:
        assert counts[residue] == sequence.count(residue)
        assert frequencies[residue] == counts[residue] / len(sequence)
        assert 0.0 <= frequencies[residue] <= 1.0
    assert result["cysteine_count"] == 3
    assert result["cysteine_fraction"] == 3 / len(sequence)
    assert result["aromaticity"] == pytest.approx(5 / len(sequence))


def test_dipeptide_mass_and_gravy_against_hand_calculation():
    result = analyze_protein("AC")
    # Average free amino acid masses minus water lost in one peptide bond.
    assert result["calculated_mass_da"] == pytest.approx(89.0932 + 121.1582 - 18.0153)
    # Kyte–Doolittle scores for alanine and cysteine, respectively.
    assert result["gravy"] == pytest.approx((1.8 + 2.5) / 2)
    assert result["aromaticity"] == 0.0
    assert result["cysteine_fraction"] == 0.5


def test_single_glycine_uses_only_terminal_pka_values():
    result = analyze_protein("G")
    assert result["calculated_length"] == 1
    # Without an ionizable side chain, this model's pI is the mean terminal pKa.
    assert result["isoelectric_point"] == pytest.approx((7.5 + 3.55) / 2, abs=1e-4)
    assert result["instability_index"] == 0.0
    assert result["cysteine_count"] == 0
    assert result["cysteine_fraction"] == 0.0


def test_instability_index_for_one_alanine_pair():
    # The Guruprasad weight for AA is 1.0, scaled by 10 / sequence length.
    assert analyze_protein("AA")["instability_index"] == 5.0


@pytest.mark.parametrize(
    "sequence, positive_pkas, negative_pkas, expected",
    [
        ("DDDD", [7.5], [4.55, *([4.05] * 4)], 3.5217),
        ("RRRR", [7.5, *([12.0] * 4)], [3.55], 12.4771),
        ("R" * 200, [7.5, *([12.0] * 200)], [3.55], 14.2989),
    ],
)
def test_extreme_pi_balances_charge_outside_default_range(
    sequence, positive_pkas, negative_pkas, expected
):
    pH = analyze_protein(sequence)["isoelectric_point"]
    # Independent Henderson–Hasselbalch calculation at the reported pH.
    positive = sum(1 / (1 + 10 ** (pH - pka)) for pka in positive_pkas)
    negative = sum(1 / (1 + 10 ** (pka - pH)) for pka in negative_pkas)
    assert positive - negative == pytest.approx(0.0, abs=1e-4)
    assert pH == pytest.approx(expected, abs=1e-4)


def test_single_cysteine_has_unit_fraction_and_zero_absent_counts():
    result = analyze_protein("C")
    assert result["cysteine_fraction"] == 1.0
    assert result["amino_acid_frequencies"]["C"] == 1.0
    assert result["amino_acid_counts"]["A"] == 0
    assert result["amino_acid_frequencies"]["A"] == 0.0


def test_ascii_letter_case_does_not_change_properties():
    assert analyze_protein("aCw") == analyze_protein("ACW")


@pytest.mark.parametrize("sequence", [None, 42, b"AC", ["A", "C"]])
def test_rejects_nonstring_input(sequence):
    with pytest.raises(TypeError, match="must be a string"):
        analyze_protein(sequence)


def test_rejects_empty_sequence():
    with pytest.raises(ValueError, match="must not be empty"):
        analyze_protein("")


@pytest.mark.parametrize("symbol", ["B", "j", "O", "U", "X", "Z", "-", "*", " ", "\n", "1", "ß", "ſ"])
def test_rejects_unsupported_symbols_and_reports_position(symbol):
    with pytest.raises(ValueError, match="at position 2") as error:
        analyze_protein(f"A{symbol}C")
    assert repr(symbol) in str(error.value)


def test_batch_preserves_annotations_and_matches_individual_analysis():
    df = pd.DataFrame(
        {
            "accession": ["fixture_a", "fixture_b", "fixture_c"],
            "sequence": ["ACC", "WY", "CCC"],
            "sequence_length": pd.array([3, 2, 3], dtype="Int64"),
            "molecular_weight_da": pd.array([321, 367, 327], dtype="Int64"),
            "ec_numbers": [[], ["2.7.1.1"], []],
        },
        index=pd.Index([8, 2, 8], name="source_row"),
    )
    original = df.copy()
    result = analyze_dataframe(df)

    pd.testing.assert_frame_equal(df, original)
    pd.testing.assert_frame_equal(result[df.columns], original)
    expected_columns = list(analyze_protein("ACC"))
    assert result.columns.tolist() == [
        *df.columns, *expected_columns, "analysis_status", "analysis_error"
    ]
    assert result["analysis_status"].tolist() == ["success"] * 3
    assert result["analysis_error"].isna().all()
    for position, sequence in enumerate(df["sequence"]):
        individual = analyze_protein(sequence)
        assert result.iloc[position][expected_columns].to_dict() == individual


def test_batch_retains_unsuccessful_rows_and_continues():
    df = pd.DataFrame(
        {
            "accession": ["fixture_a", "fixture_b", "fixture_c", "fixture_d", "fixture_e"],
            "sequence": ["CCC", "AX", "", 42, "FW"],
        },
        index=[1, 1, 4, 1, 0],
    )
    result = analyze_dataframe(df)

    pd.testing.assert_frame_equal(result[df.columns], df)
    assert result["analysis_status"].tolist() == [
        "success", "invalid_sequence", "invalid_sequence", "invalid_sequence", "success"
    ]
    failed = result.iloc[1:4]
    assert failed[list(analyze_protein("A"))].isna().all().all()
    assert "'X' at position 2" in failed["analysis_error"].iloc[0]
    assert "must not be empty" in failed["analysis_error"].iloc[1]
    assert "must be a string" in failed["analysis_error"].iloc[2]
    assert result["cysteine_count"].iloc[0] == 3
    assert result["cysteine_count"].iloc[-1] == 0


@pytest.mark.parametrize("missing", [None, pd.NA, float("nan"), pd.NaT])
def test_batch_reports_missing_sequences(missing):
    result = analyze_dataframe(pd.DataFrame({"sequence": pd.Series([missing], dtype="object")}))
    assert result.at[0, "analysis_status"] == "missing_sequence"
    assert "sequence is missing" in result.at[0, "analysis_error"]
    assert result[list(analyze_protein("A"))].isna().all().all()


def test_batch_rejects_a_list_in_a_sequence_cell_without_crashing():
    result = analyze_dataframe(pd.DataFrame({"sequence": [["A", "C"], "AC"]}))
    assert result["analysis_status"].tolist() == ["invalid_sequence", "success"]


def test_empty_batch_preserves_index_and_has_consistent_dtypes():
    df = pd.DataFrame({"sequence": pd.Series(dtype="string")}, index=pd.Index([], name="source"))
    empty = analyze_dataframe(df)
    mixed = analyze_dataframe(pd.DataFrame({"sequence": pd.array(["AC", None], dtype="string")}))

    assert empty.empty
    pd.testing.assert_index_equal(empty.index, df.index)
    assert empty.dtypes.equals(mixed.dtypes)
    assert str(empty["calculated_length"].dtype) == "Int64"
    assert str(empty["calculated_mass_da"].dtype) == "Float64"
    assert str(empty["amino_acid_counts"].dtype) == "object"
    assert str(empty["analysis_error"].dtype) == "string"


def test_batch_requires_a_dataframe():
    with pytest.raises(TypeError, match="pandas DataFrame"):
        analyze_dataframe({"sequence": ["AC"]})


def test_batch_requires_a_sequence_column():
    with pytest.raises(ValueError, match="'sequence' column"):
        analyze_dataframe(pd.DataFrame({"accession": ["fixture_a"]}))


def test_batch_rejects_duplicate_sequence_columns():
    with pytest.raises(ValueError, match="exactly one 'sequence' column"):
        analyze_dataframe(pd.DataFrame([["A", "C"]], columns=["sequence", "sequence"]))


@pytest.mark.parametrize("column", ["gravy", "analysis_status", "analysis_error"])
def test_batch_rejects_conflicting_output_columns(column):
    df = pd.DataFrame({"sequence": ["AC"], column: ["existing annotation"]})
    original = df.copy()
    with pytest.raises(ValueError, match=column):
        analyze_dataframe(df)
    pd.testing.assert_frame_equal(df, original)


@pytest.mark.parametrize("error", [TypeError, ValueError, RuntimeError])
def test_batch_propagates_unexpected_analysis_errors(monkeypatch, error):
    def broken_protparam(*args, **kwargs):
        raise error("unexpected calculation failure")

    monkeypatch.setattr(protein_analysis, "ProteinAnalysis", broken_protparam)
    with pytest.raises(error, match="unexpected calculation failure"):
        analyze_dataframe(pd.DataFrame({"sequence": ["AC"]}))
