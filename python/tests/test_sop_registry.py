"""Tests for the read-only SOP and laboratory equipment registry compiler and checker."""

from __future__ import annotations

import json
import zipfile
from pathlib import Path

import pytest

from craftbio_pnt.cli import main as cli_main
from craftbio_pnt.sop_registry import (
    REGISTRY_SCHEMA_VERSION,
    check_protocol_pnt,
    compile_registry,
    load_equipment_inventory,
    validate_registry_schema,
)

FIXTURES_DIR = Path(__file__).resolve().parent / "fixtures" / "sop_registry"
PROTOCOLS_DIR = FIXTURES_DIR / "protocolos"
INVENTORY_CSV = FIXTURES_DIR / "inventario.csv"
PNT_VALIDO = FIXTURES_DIR / "pnt_valido.json"


def _write_minimal_xlsx(path: Path, rows: list[list[str]], sheet_name: str = "Inventario") -> None:
    """Create a minimal standards-compliant OOXML .xlsx file using only stdlib zipfile."""
    shared_strings: list[str] = []
    ss_index: dict[str, int] = {}

    def intern(val: str) -> int:
        if val not in ss_index:
            ss_index[val] = len(shared_strings)
            shared_strings.append(val)
        return ss_index[val]

    def col_letter(idx: int) -> str:
        res = ""
        n = idx + 1
        while n > 0:
            n, rem = divmod(n - 1, 26)
            res = chr(65 + rem) + res
        return res

    sheet_rows_xml: list[str] = []
    for r_idx, row in enumerate(rows, start=1):
        cells_xml: list[str] = []
        for c_idx, val in enumerate(row):
            s_idx = intern(val)
            ref = f"{col_letter(c_idx)}{r_idx}"
            cells_xml.append(f'<c r="{ref}" t="s"><v>{s_idx}</v></c>')
        sheet_rows_xml.append(f'<row r="{r_idx}">{"".join(cells_xml)}</row>')

    sheet_xml = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">'
        f'<sheetData>{"".join(sheet_rows_xml)}</sheetData>'
        "</worksheet>"
    )
    ss_items = "".join(f"<si><t>{s}</t></si>" for s in shared_strings)
    ss_xml = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<sst xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">'
        f"{ss_items}</sst>"
    )
    wb_xml = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<workbook xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main" '
        'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships">'
        f'<sheets><sheet name="{sheet_name}" sheetId="1" r:id="rId1"/></sheets>'
        "</workbook>"
    )
    wb_rels_xml = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
        '<Relationship Id="rId1" '
        'Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/worksheet" '
        'Target="worksheets/sheet1.xml"/>'
        "</Relationships>"
    )
    with zipfile.ZipFile(path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        zf.writestr("xl/workbook.xml", wb_xml)
        zf.writestr("xl/_rels/workbook.xml.rels", wb_rels_xml)
        zf.writestr("xl/sharedStrings.xml", ss_xml)
        zf.writestr("xl/worksheets/sheet1.xml", sheet_xml)


def test_compile_registry_parses_sops_ignores_notes_and_validates_schema() -> None:
    registry = compile_registry(PROTOCOLS_DIR, INVENTORY_CSV)
    assert registry["schema_version"] == REGISTRY_SCHEMA_VERSION
    assert registry["descriptor_only"] is True
    assert registry["purchasing_enabled"] is False
    assert len(registry["sources_sha256"]) == 64

    sop_ids = [s["id"] for s in registry["sops"]]
    assert sop_ids == ["SOP-BIO-MET-001", "SOP-BIO-MET-002", "SOP-BIO-MET-003"]
    by_id = {s["id"]: s for s in registry["sops"]}
    assert by_id["SOP-BIO-MET-001"]["estado"] == "validado"
    assert by_id["SOP-BIO-MET-001"]["equipos"] == ["EQ-001", "Centrifuga Refrigerada"]
    assert by_id["SOP-BIO-MET-002"]["estado"] == "borrador"
    assert by_id["SOP-BIO-MET-002"]["equipos"] == ["EQ-001", "EQ-002"]
    assert by_id["SOP-BIO-MET-003"]["estado"] == "obsoleto"

    ignored_paths = [item["path"] for item in registry["ignored"]]
    assert any(p.endswith("nota_sin_frontmatter.md") for p in ignored_paths)

    assert len(registry["equipment"]) == 3
    eq_by_id = {e["id"]: e for e in registry["equipment"]}
    assert eq_by_id["EQ-001"]["available"] is True
    assert eq_by_id["EQ-002"]["available"] is False
    assert eq_by_id["EQ-003"]["available"] is True

    errors = validate_registry_schema(registry)
    assert errors == []


def test_xlsx_inventory_reader_stdlib_only(tmp_path: Path) -> None:
    xlsx_path = tmp_path / "inventario.xlsx"
    _write_minimal_xlsx(
        xlsx_path,
        [
            ["ID", "Equipo", "Estado"],
            ["EQ-010", "Termociclador qPCR", "En uso"],
            ["EQ-011", "Lector Placas", "Fuera de servicio"],
        ],
    )
    items = load_equipment_inventory(xlsx_path)
    assert [(i["id"], i["equipo"], i["available"]) for i in items] == [
        ("EQ-010", "Termociclador qPCR", True),
        ("EQ-011", "Lector Placas", False),
    ]

    bad_xlsx = tmp_path / "sin_hoja.xlsx"
    _write_minimal_xlsx(bad_xlsx, [["ID", "Equipo", "Estado"]], sheet_name="OtraHoja")
    with pytest.raises(ValueError, match="Inventario"):
        load_equipment_inventory(bad_xlsx)


def test_duplicate_sop_id_is_rejected(tmp_path: Path) -> None:
    proto_dir = tmp_path / "protocolos"
    proto_dir.mkdir()
    content = (
        "---\n"
        "type: SOP\n"
        "id: SOP-BIO-DUP-001\n"
        "version: 1.0.0\n"
        "estado: validado\n"
        "modelo: demo\n"
        "equipos: [EQ-001]\n"
        "---\n# Dup\n"
    )
    (proto_dir / "a.md").write_text(content, encoding="utf-8")
    (proto_dir / "b.md").write_text(content, encoding="utf-8")
    with pytest.raises(ValueError, match="SOP-BIO-DUP-001"):
        compile_registry(proto_dir, INVENTORY_CSV)


def test_unsupported_frontmatter_shape_names_file_and_field(tmp_path: Path) -> None:
    proto_dir = tmp_path / "protocolos"
    proto_dir.mkdir()
    bad_file = proto_dir / "malformado.md"
    bad_file.write_text(
        "---\n"
        "type: SOP\n"
        "id: SOP-BIO-BAD-001\n"
        "version: 1.0.0\n"
        "estado: validado\n"
        "modelo: >\n"
        "  multilinea\n"
        "equipos: [EQ-001]\n"
        "---\n# Mal\n",
        encoding="utf-8",
    )
    with pytest.raises(ValueError) as exc_info:
        compile_registry(proto_dir, INVENTORY_CSV)
    msg = str(exc_info.value)
    assert "malformado.md" in msg
    assert "modelo" in msg

    # Non-SOP markdown note with arbitrary YAML goes to ignored without raising
    non_sop_dir = tmp_path / "non_sop"
    non_sop_dir.mkdir()
    (non_sop_dir / "plantilla.md").write_text(
        "---\ntype: plantilla\nmodelo: >\n  bloque libre\n---\n# Plantilla\n",
        encoding="utf-8",
    )
    reg = compile_registry(non_sop_dir, INVENTORY_CSV)
    assert reg["sops"] == []
    assert reg["ignored"] == [{"path": "plantilla.md", "reason": "not_type_SOP"}]


def test_check_protocol_pnt_valid_borrador_obsoleto_and_equipment_states(tmp_path: Path) -> None:
    registry = compile_registry(PROTOCOLS_DIR, INVENTORY_CSV)
    pnt = json.loads(PNT_VALIDO.read_text(encoding="utf-8"))

    # 1. Valid SOP + available equipment (matches by ID and Equipo, case/space insensitive)
    rep_ok = check_protocol_pnt(pnt, registry, strict=True)
    assert rep_ok["ok"] is True
    assert rep_ok["sop_status"] == "validado"
    assert rep_ok["equipment_status"] == "available"
    assert rep_ok["warnings"] == []

    # 2. Borrador SOP passes with explicit warning
    pnt_draft = {**pnt, "id": "SOP-BIO-MET-002", "equipment": ["EQ-001"]}
    rep_draft = check_protocol_pnt(pnt_draft, registry, strict=True)
    assert rep_draft["ok"] is True
    assert rep_draft["sop_status"] == "borrador"
    assert any("borrador" in w for w in rep_draft["warnings"])

    # 3. Obsoleto SOP fails in strict mode
    pnt_obs = {**pnt, "id": "SOP-BIO-MET-003", "equipment": ["EQ-001"]}
    rep_obs = check_protocol_pnt(pnt_obs, registry, strict=True)
    assert rep_obs["ok"] is False
    assert rep_obs["sop_status"] == "obsoleto"

    # 4. Equipment not "En uso" -> missing_or_unavailable
    pnt_maint = {**pnt, "equipment": ["EQ-002"]}
    rep_maint = check_protocol_pnt(pnt_maint, registry, strict=True)
    assert rep_maint["ok"] is False
    assert rep_maint["equipment_status"] == "missing_or_unavailable"
    assert rep_maint["equipment_results"][0]["reason"] == "not_in_use"

    # 5. Missing equipment (no fuzzy matching allowed) -> missing_or_unavailable
    pnt_missing = {**pnt, "equipment": ["HPLC"]}
    rep_missing = check_protocol_pnt(pnt_missing, registry, strict=True)
    assert rep_missing["ok"] is False
    assert rep_missing["equipment_status"] == "missing_or_unavailable"
    assert rep_missing["equipment_results"][0]["reason"] == "not_found"


def test_cli_sop_compile_rejects_out_inside_repo_and_writes_outside(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    repo_root = Path(__file__).resolve().parents[2]
    inside_out = repo_root / "should_not_be_created_registry.json"
    rc_bad = cli_main(
        [
            "sop-compile",
            "--protocols-dir",
            str(PROTOCOLS_DIR),
            "--inventory-path",
            str(INVENTORY_CSV),
            "--out",
            str(inside_out),
        ]
    )
    assert rc_bad != 0
    assert not inside_out.exists()

    outside_out = tmp_path / "sop_and_equipment_registry.json"
    rc_ok = cli_main(
        [
            "sop-compile",
            "--protocols-dir",
            str(PROTOCOLS_DIR),
            "--inventory-path",
            str(INVENTORY_CSV),
            "--out",
            str(outside_out),
            "--json",
        ]
    )
    assert rc_ok == 0
    assert outside_out.is_file()
    written = json.loads(outside_out.read_text(encoding="utf-8"))
    assert written["schema_version"] == REGISTRY_SCHEMA_VERSION
    assert validate_registry_schema(written) == []


def test_cli_sop_check_strict_and_json_output(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    rc = cli_main(
        [
            "sop-check",
            str(PNT_VALIDO),
            "--strict",
            "--protocols-dir",
            str(PROTOCOLS_DIR),
            "--inventory-path",
            str(INVENTORY_CSV),
            "--json",
        ]
    )
    assert rc == 0
    payload = json.loads(capsys.readouterr().out)
    assert payload["ok"] is True
    assert payload["equipment_status"] == "available"

    bad_pnt_path = tmp_path / "pnt_obsoleto.json"
    bad_pnt = json.loads(PNT_VALIDO.read_text(encoding="utf-8"))
    bad_pnt["id"] = "SOP-BIO-MET-003"
    bad_pnt_path.write_text(json.dumps(bad_pnt), encoding="utf-8")
    rc_bad = cli_main(
        [
            "sop-check",
            str(bad_pnt_path),
            "--strict",
            "--protocols-dir",
            str(PROTOCOLS_DIR),
            "--inventory-path",
            str(INVENTORY_CSV),
            "--json",
        ]
    )
    assert rc_bad != 0
    payload_bad = json.loads(capsys.readouterr().out)
    assert payload_bad["ok"] is False
    assert payload_bad["sop_status"] == "obsoleto"
