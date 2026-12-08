"""Round-trip synthetic protein data through the public export functions."""

from datetime import datetime
from io import StringIO
import json

import pandas as pd
from Bio import SeqIO

from src import data_export as export, search_workflow
from src.protein_statistics import describe_protein_properties, mean_amino_acid_composition


def test_protein_and_summary_csv_roundtrip():
    frame = export.raw_sequence_frame(search_workflow.analyze_sequence("MKACVGLCT"))
    frame["ec_numbers"] = [("1.8.5.4", "1.8.5.8")]
    original = frame.copy(deep=True)
    reloaded = pd.read_csv(StringIO(export.protein_csv(frame)))
    assert reloaded.at[0, "calculated_mass_da"] == frame.at[0, "calculated_mass_da"]
    assert json.loads(reloaded.at[0, "ec_numbers"]) == ["1.8.5.4", "1.8.5.8"]
    assert json.loads(reloaded.at[0, "amino_acid_counts"])["C"] == 2
    assert json.loads(reloaded.at[0, "amino_acid_frequencies"])["C"] == 2 / 9
    stats = pd.read_csv(StringIO(export.table_csv(describe_protein_properties(frame), "property")))
    assert stats["std"].isna().all()
    comp = pd.read_csv(StringIO(export.table_csv(mean_amino_acid_composition(frame), "amino_acid")))
    assert len(comp) == 20
    assert comp.loc[comp.amino_acid.eq("C"), "total_residue_count"].item() == 2
    pd.testing.assert_frame_equal(original, frame)


def test_fasta_roundtrip_keeps_duplicate_ids_and_exact_letter_case():
    frame = pd.DataFrame({
        "accession": ["Q9Y6N5", "Q9Y6N5", "Q9Y6N5", "Q9Y6N5", None],
        "sequence": ["AcD", "C", "AX", pd.NA, "W"],
    }, index=[1, 1, 1, 1, 1])
    fasta = export.sequences_fasta(frame)
    records = list(SeqIO.parse(StringIO(fasta.content), "fasta"))
    assert [record.id for record in records] == ["Q9Y6N5", "Q9Y6N5__2", "record_5"]
    assert [str(record.seq) for record in records] == ["AcD", "C", "W"]
    assert "accession=Q9Y6N5" in records[1].description
    assert fasta.excluded == {"Invalid sequence or unsupported residue": 1, "Missing sequence": 1}
    assert fasta.written == 3
    assert not export.sequences_fasta(frame.iloc[:0]).content


def test_raw_fasta_provenance_json_and_filenames():
    sequence = "MKACVGLCT"
    frame = export.raw_sequence_frame(search_workflow.analyze_sequence(sequence))
    record = SeqIO.read(StringIO(export.sequences_fasta(frame).content), "fasta")
    assert record.id == "user_provided_sequence_1"
    assert str(record.seq) == sequence
    json_text = export.provenance_json({"search_mode": "raw_sequence", "total_database_matches": None})
    data = json.loads(json_text)
    assert data["application_version"] == "0.1"
    assert datetime.fromisoformat(data["exported_at"]).utcoffset().total_seconds() == 0
    assert sequence not in json_text
    assert data["total_database_matches"] is None
    assert export.filename_stem("../Bad protein / name") == "Bad-protein-name"


def test_csv_protects_external_text_but_preserves_numbers_and_source():
    import csv

    payloads = ["=1+2", " +1", "@text", "\ttext", "＝1", "'original", 'plain,"quoted"']
    source = pd.DataFrame({"organism": payloads, "gravy": [-0.5] * len(payloads)})
    exported = list(csv.DictReader(StringIO(export.table_csv(source))))
    assert [row["organism"] for row in exported] == ["'" + value for value in payloads[:-1]] + payloads[-1:]
    assert all(row["gravy"] == "-0.5" for row in exported)
    assert source["organism"].tolist() == payloads
