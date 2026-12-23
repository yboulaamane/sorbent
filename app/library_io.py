"""Small-library I/O and reporting. No Streamlit state or disk writes."""

from __future__ import annotations

import csv
import io
import re
from collections import Counter
from dataclasses import dataclass

MAX_ROWS = 1000
MAX_BYTES = 2_000_000
MAX_SMILES = 512
MAX_ID = 100
DESCRIPTORS = {
    "molecular_weight": "MW (Da)",
    "clogp": "cLogP",
    "tpsa": "TPSA (Å²)",
    "hbd": "HBD",
    "hba": "HBA",
    "rotatable_bonds": "Rotatable bonds",
    "fraction_csp3": "Fraction Csp³",
    "rings": "Rings",
}


@dataclass
class Run:
    name: str
    rows: list[dict]
    counts: dict[str, int]
    config: dict
    versions: dict[str, str]

    @property
    def kept(self) -> list[dict]:
        return [r for r in self.rows if r["score"] is not None]

    @property
    def submitted(self) -> list[tuple[str, str]]:
        return [
            (r["identifier"], r["input_smiles"])
            for r in sorted(self.rows, key=lambda x: x["input_order"])
        ]


def decode(data: bytes) -> str:
    if len(data) > MAX_BYTES:
        raise ValueError("Use a UTF-8 file under 2 MB.")
    try:
        text = data.decode("utf-8-sig")
    except UnicodeDecodeError as exc:
        raise ValueError("Save the library as UTF-8 text.") from exc
    if "\x00" in text:
        raise ValueError("This looks like a binary file. Use a CSV or SMILES file.")
    return text


def csv_header(text: str) -> list[str]:
    try:
        fields = next(csv.reader(io.StringIO(text), strict=True), [])
    except csv.Error as exc:
        raise ValueError(f"Invalid CSV header ({exc}).") from exc
    names = [name.strip() for name in fields]
    if not names or not all(names) or len(names) != len(set(names)) or len(names) > 128:
        raise ValueError("Use a header with distinct, nonempty column names (up to 128).")
    return names


def read_library(
    text: str, smiles_col: str | None = None, id_col: str | None = None
) -> list[tuple[str, str]]:
    """Read SMILES first, or a CSV with explicitly chosen columns. Preserve order."""
    if len(text.encode("utf-8")) > MAX_BYTES:
        raise ValueError("Use a library under 2 MB.")
    records = []
    ids = set()

    def add(number: int, smiles: str, identifier: str) -> None:
        if len(records) >= MAX_ROWS:
            raise ValueError(f"Split this library into batches of at most {MAX_ROWS:,} rows.")
        identifier = identifier.strip() or f"mol-{len(records) + 1:04d}"
        smiles = smiles.strip()
        if not identifier.isprintable() or len(identifier) > MAX_ID:
            raise ValueError(f"Row {number} needs a printable ID of at most {MAX_ID} characters.")
        if identifier in ids:
            raise ValueError(f"Row {number} repeats a compound ID. Give each row a unique ID.")
        if (
            not smiles
            or len(smiles) > MAX_SMILES
            or re.search(r"\s", smiles)
            or not smiles.isprintable()
        ):
            raise ValueError(f"Row {number} needs one SMILES string of 1–{MAX_SMILES} characters.")
        ids.add(identifier)
        records.append((identifier, smiles))

    if smiles_col is not None:
        names = csv_header(text)
        if id_col == smiles_col:
            raise ValueError("Choose different columns for SMILES and IDs.")
        si = names.index(smiles_col)
        ii = names.index(id_col) if id_col is not None else None
        reader = csv.reader(io.StringIO(text), strict=True)
        try:
            next(reader)
            for values in reader:
                if not values:
                    continue
                if len(names) != len(values):
                    raise ValueError(
                        f"Row {reader.line_num} has a different length from the header."
                    )
                add(reader.line_num, values[si], values[ii] if ii is not None else "")
        except csv.Error as exc:
            raise ValueError(f"Malformed CSV near row {reader.line_num}.") from exc
    else:
        for i, line in enumerate(text.splitlines(), 1):
            if line.strip() and not line.lstrip().startswith("#"):
                smiles, *identifier = line.split(maxsplit=1)
                add(i, smiles, identifier[0] if identifier else "")
    if not records:
        raise ValueError("Add at least one compound to run triage.")
    return records


def status(row: dict) -> str:
    if not row["parse_ok"]:
        return "Invalid"
    if row["duplicate_of"] is not None:
        return "Duplicate"
    if row["score"] is None:
        return "Excluded"
    return "Retained"


def issues(row: dict) -> str:
    if not row["parse_ok"]:
        return row["parse_error"] or "Processing failed"
    if row["duplicate_of"] is not None:
        return f"Same as {row['duplicate_of']}"
    return " · ".join(
        [a["name"] for a in row["alerts"]] + [r["name"] for r in row["rules"] if not r["passed"]]
    )


def select_rows(
    rows: list[dict],
    query: str = "",
    alerts: str = "All",
    representatives: bool = False,
    limit: int | None = None,
) -> list[dict]:
    query = query.strip().casefold()
    out = []
    for row in rows:
        if row["score"] is None:
            continue
        if query and not any(
            query in (row.get(k) or "").casefold()
            for k in ("identifier", "standard_smiles", "input_smiles", "inchikey")
        ):
            continue
        if alerts == "Flagged" and not row["alerts"]:
            continue
        if alerts == "Unflagged" and row["alerts"]:
            continue
        if representatives and not row["is_cluster_representative"]:
            continue
        out.append(row)
    return out[:limit]


def run_triage(
    name: str,
    records: list[tuple[str, str]],
    rules: list[str],
    catalogs: list[str],
    deduplicate: bool = True,
    cluster: bool = True,
) -> Run:
    """Use Sorbent's real API. Always retain the complete audit trail."""
    import sorbent
    from rdkit import rdBase
    from sorbent.chem.pipeline import finalize, process_chunk
    from sorbent.schemas.filters import TriageConfig

    if not 1 <= len(records) <= MAX_ROWS:
        raise ValueError("Select between 1 and 1,000 compounds.")
    config = TriageConfig(
        rule_sets=rules, alert_catalogs=catalogs, deduplicate=deduplicate, cluster=cluster
    )
    settings = config.model_dump(mode="json")
    processed = process_chunk(records, settings)
    rows, counts = finalize(processed, config)
    if len(rows) != len(records) or Counter(r["identifier"] for r in rows) != Counter(
        k for k, _ in records
    ):
        raise RuntimeError("The engine returned an incomplete audit trail.")
    # Keep the original order available even though finalize sorts by score.
    position = {ident: i for i, (ident, _) in enumerate(records, 1)}
    for row in rows:
        row["input_order"] = position[row["identifier"]]
    return Run(
        name, rows, counts, settings, {"Sorbent": sorbent.__version__, "RDKit": rdBase.rdkitVersion}
    )


def export_fields(row: dict) -> dict:
    return {
        "id": row["identifier"],
        "status": status(row),
        "score": row["score"],
        "input_order": row["input_order"],
        "input_smiles": row["input_smiles"],
        "standard_smiles": row["standard_smiles"],
        "inchikey": row["inchikey"],
        "cluster": row["cluster_id"],
        "representative": row["is_cluster_representative"],
        "duplicate_of": row["duplicate_of"],
        "error": row["parse_error"],
        "scaffold": row["murcko_scaffold"],
        "alerts": " | ".join(f"{a['catalog']} / {a['name']}" for a in row["alerts"]),
        "rules": " | ".join(
            f"{r['name']}={'pass' if r['passed'] else 'fail'}" for r in row["rules"]
        ),
        **(row["descriptors"] or {}),
        **{f"score_{k}": v for k, v in row["score_breakdown"].items()},
    }


def export_csv(rows: list[dict]) -> bytes:
    # Quote formula-like cells for spreadsheet clients. JSON keeps exact input.
    def safe(v: object) -> object:
        if isinstance(v, str) and v.lstrip().startswith(("=", "+", "-", "@")):
            return "'" + v
        return v

    values = [export_fields(row) for row in rows]
    if not values:
        return b""
    fields = list(dict.fromkeys(k for row in values for k in row))
    out = io.StringIO(newline="")
    writer = csv.DictWriter(out, fieldnames=fields)
    writer.writeheader()
    for data in values:
        writer.writerow({k: safe(v) for k, v in data.items()})
    return out.getvalue().encode("utf-8-sig")


def export_sdf(rows: list[dict]) -> bytes:
    from rdkit import Chem
    from rdkit.Chem import rdDepictor

    out = io.StringIO()
    writer = Chem.SDWriter(out)
    try:
        for row in rows:
            mol = Chem.MolFromSmiles(row["standard_smiles"])
            if mol is None:
                raise ValueError("Could not regenerate one of the selected structures.")
            rdDepictor.Compute2DCoords(mol)
            mol.SetProp("_Name", row["identifier"])
            for key, value in export_fields(row).items():
                if value is not None:
                    mol.SetProp(key, str(value))
            writer.write(mol)
        writer.flush()
        return out.getvalue().encode("utf-8")
    finally:
        writer.close()
