"""Integration suite for an environment containing requirements.txt."""

import io
import json
import unittest
from dataclasses import asdict
from importlib.util import find_spec
from pathlib import Path

from app.library_io import export_sdf, read_library, run_triage

ROOT = Path(__file__).resolve().parents[1]
ENGINE = find_spec("rdkit") and find_spec("sorbent")


@unittest.skipUnless(ENGINE, "Requires Sorbent and RDKit")
class EngineTests(unittest.TestCase):
    def test_end_to_end(self) -> None:
        from rdkit import Chem

        records = read_library((ROOT / "example.smi").read_text() + "\nC1CC broken")
        run = run_triage("test", records, ["veber"], ["pains", "brenk"])
        self.assertEqual(run.counts["parse_failed"], 1)
        self.assertGreaterEqual(run.counts["duplicates_removed"], 1)
        self.assertEqual(run.submitted, records)
        self.assertEqual(len(run.rows), len(records))
        self.assertTrue(any(r["alerts"] for r in run.kept))
        self.assertEqual(
            run.counts["clusters"], sum(r["is_cluster_representative"] for r in run.kept)
        )
        self.assertEqual(run.kept, sorted(run.kept, key=lambda r: (-r["score"], r["identifier"])))
        self.assertIn("versions", json.loads(json.dumps(asdict(run))))
        sdf = export_sdf(run.kept)
        mols = list(Chem.ForwardSDMolSupplier(io.BytesIO(sdf)))
        self.assertEqual([m.GetProp("_Name") for m in mols], [r["identifier"] for r in run.kept])

    def test_disabled_settings(self) -> None:
        rows = read_library("CCO a\nCCO b")
        run = run_triage("duplicates", rows, [], ["pains"], deduplicate=False, cluster=False)
        self.assertEqual(len(run.kept), 2)
        self.assertTrue(all(r["cluster_id"] is None for r in run.kept))


@unittest.skipUnless(ENGINE and find_spec("streamlit"), "Requires Streamlit and the engine")
class AppTests(unittest.TestCase):
    def test_workflow(self) -> None:
        from streamlit.testing.v1 import AppTest

        app = AppTest.from_file(str(ROOT.parent / "streamlit_app.py"), default_timeout=45).run()
        self.assertFalse(app.exception, str(app.exception))
        self.assertEqual(app.session_state["run"].counts["submitted"], 18)
        for view in ["Compounds", "Quality checks", "Export", "Overview"]:
            app.radio(key="workflow").set_value(view).run()
            self.assertFalse(app.exception, str(app.exception))


if __name__ == "__main__":
    unittest.main()
