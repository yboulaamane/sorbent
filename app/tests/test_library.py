import csv
import io
import unittest
from pathlib import Path

from app.library_io import (
    MAX_BYTES,
    MAX_ROWS,
    Run,
    csv_header,
    decode,
    export_csv,
    issues,
    read_library,
    select_rows,
    status,
)


def record(ident: str = "Compound A", **changes: object) -> dict:
    return dict(
        {
            "identifier": ident,
            "parse_ok": True,
            "score": 0.0,
            "input_order": 1,
            "parse_error": None,
            "standard_smiles": "CCO",
            "input_smiles": "CCO",
            "inchikey": None,
            "cluster_id": 0,
            "is_cluster_representative": False,
            "duplicate_of": None,
            "descriptors": {"clogp": -0.02},
            "murcko_scaffold": "",
            "rules": [],
            "alerts": [],
            "score_breakdown": {},
        },
        **changes,
    )


class InputTests(unittest.TestCase):
    def test_smi(self) -> None:
        self.assertEqual(
            read_library(" # header\n CCO   first sample \nO"),
            [("first sample", "CCO"), ("mol-0002", "O")],
        )

    def test_csv_mapping(self) -> None:
        text = decode(b'\xef\xbb\xbf ID , Structure ,extra\r\n"1,2",CCO,other\r\n,CO,\r\n')
        self.assertEqual(csv_header(text), ["ID", "Structure", "extra"])
        self.assertEqual(
            read_library(text, "Structure", "ID"), [("1,2", "CCO"), ("mol-0002", "CO")]
        )

    def test_bad_csv(self) -> None:
        for text in ["x,x\nC,O", "x,y\nC", 'x,y\nC,"oops', "x,\nCO,"]:
            with self.subTest(text=text), self.assertRaises(ValueError):
                read_library(text, "x")

    def test_limits(self) -> None:
        self.assertEqual(len(read_library("O\n" * MAX_ROWS)), MAX_ROWS)
        for text in [
            "O\n" * (MAX_ROWS + 1),
            "# empty",
            "C same\nN same",
            "C" * 513,
            "C " + "i" * 101,
        ]:
            with self.assertRaises(ValueError):
                read_library(text)
        for raw in [b"\x00", b"\xff", b"X" * (MAX_BYTES + 1)]:
            with self.assertRaises(ValueError):
                decode(raw)

    def test_example(self) -> None:
        rows = read_library((Path(__file__).resolve().parents[1] / "example.smi").read_text())
        self.assertEqual(len(rows), 18)
        self.assertEqual(rows[1][0], "Aspirin sodium")


class OutputTests(unittest.TestCase):
    def test_issues(self) -> None:
        bad = record("bad", parse_ok=False, parse_error="Parse failed", score=None)
        duplicate = record("dup", duplicate_of="First", score=None)
        self.assertEqual((status(bad), issues(bad)), ("Invalid", "Parse failed"))
        self.assertEqual((status(duplicate), issues(duplicate)), ("Duplicate", "Same as First"))
        self.assertEqual(status(record()), "Retained")
        self.assertEqual(select_rows([bad, duplicate]), [])

    def test_filters_and_order(self) -> None:
        a = record("First ranked", input_order=2, is_cluster_representative=True)
        b = record("Second ranked", alerts=[{"name": "Sample", "catalog": "Test"}])
        run = Run("test", [a, b], {}, {}, {})
        self.assertEqual(run.submitted[0][0], "Second ranked")
        self.assertEqual(select_rows(run.rows, representatives=True), [a])
        self.assertEqual(select_rows(run.rows, alerts="Flagged"), [b])
        self.assertEqual(select_rows(run.rows, "SECOND"), [b])
        self.assertEqual(select_rows(run.rows, "CCO", limit=1), [a])
        self.assertEqual(select_rows(run.rows, alerts="Unflagged"), [a])

    def test_spreadsheet_and_missing_values(self) -> None:
        rows = [record("=1+1", parse_ok=False, descriptors=None), record("mol, two")]
        text = export_csv(rows).decode("utf-8-sig")
        a, b = list(csv.DictReader(io.StringIO(text)))
        self.assertEqual(a["id"], "'=1+1")
        self.assertEqual(a["clogp"], "")
        self.assertEqual(b["id"], "mol, two")
        self.assertEqual(b["clogp"], "-0.02")
        self.assertEqual(rows[0]["identifier"], "=1+1")


if __name__ == "__main__":
    unittest.main()
