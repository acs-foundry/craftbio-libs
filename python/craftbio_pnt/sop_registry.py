"""Read-only SOP and laboratory equipment registry compiler and ProtocolPNT cross-checker.

Strictly standard-library implementation (no PyYAML, no openpyxl) and descriptor-only:
never issues orders, bookings, or mutations against source protocols or inventories.
"""

from __future__ import annotations

import csv
import hashlib
import json
import re
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path
from typing import Any

from craftbio_pnt.canonical import canonical_sha256_hex
from craftbio_pnt.schemas import Draft202012Validator, _fallback_validate

REGISTRY_SCHEMA_VERSION = "craftbio-sop-registry/1.3"
REGISTRY_SEMVER = "1.3.0"

SOP_ID_RE = re.compile(r"^(SOP|PNT)-[A-Z0-9]+-[A-Z0-9]+-[0-9]{3,}$")
SEMVER_RE = re.compile(r"^\d+\.\d+\.\d+$")
ALLOWED_SOP_STATES: tuple[str, ...] = ("borrador", "revision", "validado", "obsoleto")
USED_FRONTMATTER_FIELDS: frozenset[str] = frozenset({"id", "version", "estado", "modelo", "equipos"})
IN_USE_STATE = "En uso"

_CELL_COL_RE = re.compile(r"^([A-Z]+)")
_XML_MAIN_NS = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
_XML_REL_NS = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"
_XML_PKG_REL_NS = "http://schemas.openxmlformats.org/package/2006/relationships"


def default_registry_schema_path() -> Path:
    """Return path to `schemas/pnt/v1.3/sop_equipment_registry.schema.json`."""
    return (
        Path(__file__).resolve().parents[2]
        / "schemas"
        / "pnt"
        / "v1.3"
        / "sop_equipment_registry.schema.json"
    )


def _sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _strip_yaml_comment(raw: str) -> str:
    """Strip a trailing YAML comment (`# ...` outside quotes) and outer whitespace."""
    in_quote: str | None = None
    escape = False
    for idx, ch in enumerate(raw):
        if escape:
            escape = False
            continue
        if in_quote is not None:
            if ch == "\\" and in_quote == '"':
                escape = True
            elif ch == in_quote:
                in_quote = None
            continue
        if ch in ('"', "'"):
            in_quote = ch
        elif ch == "#" and (idx == 0 or raw[idx - 1].isspace()):
            return raw[:idx].strip()
    return raw.strip()


def _unquote_scalar(raw: str, file_label: str, field: str) -> str:
    val = raw.strip()
    if not val:
        return ""
    if val[0] in ("'", '"'):
        quote = val[0]
        if len(val) < 2 or val[-1] != quote:
            raise ValueError(f"{file_label}: unclosed quote in field '{field}'")
        inner = val[1:-1]
        if quote == '"':
            inner = inner.replace('\\"', '"').replace("\\\\", "\\")
        else:
            inner = inner.replace("''", "'")
        return inner
    if val[0] in ("{", "}", "|", ">", "&", "*"):
        raise ValueError(
            f"{file_label}: unsupported YAML syntax in field '{field}': {val!r}"
        )
    return val


def _parse_inline_list(raw: str, file_label: str, field: str) -> list[str]:
    text = raw.strip()
    if not text.startswith("[") or not text.endswith("]"):
        raise ValueError(
            f"{file_label}: unsupported inline list syntax in field '{field}': {raw!r}"
        )
    inner = text[1:-1].strip()
    if not inner:
        return []
    items: list[str] = []
    buf: list[str] = []
    in_quote: str | None = None
    escape = False
    for ch in inner:
        if escape:
            buf.append(ch)
            escape = False
            continue
        if in_quote is not None:
            if ch == "\\" and in_quote == '"':
                escape = True
                buf.append(ch)
            elif ch == in_quote:
                in_quote = None
                buf.append(ch)
            else:
                buf.append(ch)
            continue
        if ch in ('"', "'"):
            in_quote = ch
            buf.append(ch)
        elif ch in ("[", "]", "{", "}"):
            raise ValueError(
                f"{file_label}: nested collection not supported in field '{field}'"
            )
        elif ch == ",":
            token = "".join(buf).strip()
            if not token:
                raise ValueError(
                    f"{file_label}: empty element in inline list field '{field}'"
                )
            items.append(_unquote_scalar(token, file_label, field))
            buf = []
        else:
            buf.append(ch)
    if in_quote is not None:
        raise ValueError(f"{file_label}: unclosed quote in inline list field '{field}'")
    tail = "".join(buf).strip()
    if tail:
        items.append(_unquote_scalar(tail, file_label, field))
    return items


def parse_frontmatter(text: str, file_label: str) -> dict[str, str | list[str]] | None:
    """Parse minimal YAML frontmatter (key: value, inline lists, block lists) without PyYAML."""
    lines = text.splitlines()
    if not lines or lines[0].strip() != "---":
        return None
    end_idx: int | None = None
    for idx in range(1, len(lines)):
        if lines[idx].strip() in ("---", "..."):
            end_idx = idx
            break
    if end_idx is None:
        return None

    fm_lines = lines[1:end_idx]
    # Quick top-level check for `type:` so non-SOP notes with arbitrary YAML go to `ignored` cleanly.
    raw_doc_type: str | None = None
    for ln in fm_lines:
        if ln and not ln[0].isspace() and ":" in ln:
            k, _, r = ln.partition(":")
            if k.strip() == "type":
                raw_doc_type = _strip_yaml_comment(r).strip("'\"")
                break
    if raw_doc_type != "SOP":
        return {"type": raw_doc_type or ""}

    data: dict[str, str | list[str]] = {}
    i = 0
    while i < len(fm_lines):
        line = fm_lines[i]
        stripped = line.strip()
        if not stripped or stripped.startswith("#"):
            i += 1
            continue
        if line[0].isspace():
            # Stray indented line outside a recognized block list
            i += 1
            continue
        if ":" not in line:
            i += 1
            continue
        key, _, rest = line.partition(":")
        key = key.strip()
        val_raw = _strip_yaml_comment(rest)

        if key not in USED_FRONTMATTER_FIELDS and key != "type":
            # Consume any indented continuation lines belonging to unused keys
            i += 1
            while i < len(fm_lines) and (
                not fm_lines[i].strip()
                or fm_lines[i][0].isspace()
                or fm_lines[i].lstrip().startswith("- ")
            ):
                if fm_lines[i].strip() and not fm_lines[i][0].isspace() and not fm_lines[i].startswith("-"):
                    break
                i += 1
            continue

        if val_raw == "":
            # Expect either block list (`- item`) or empty value
            items: list[str] = []
            j = i + 1
            saw_block_item = False
            while j < len(fm_lines):
                sub = fm_lines[j]
                sub_s = sub.strip()
                if not sub_s or sub_s.startswith("#"):
                    j += 1
                    continue
                if sub_s.startswith("- ") or sub_s == "-":
                    saw_block_item = True
                    item_raw = _strip_yaml_comment(sub_s[1:])
                    if not item_raw:
                        raise ValueError(
                            f"{file_label}: empty block list item in field '{key}'"
                        )
                    if item_raw.startswith(("[", "{", "|", ">")):
                        raise ValueError(
                            f"{file_label}: unsupported nested block item in field '{key}'"
                        )
                    items.append(_unquote_scalar(item_raw, file_label, key))
                    j += 1
                    continue
                if sub[0].isspace():
                    raise ValueError(
                        f"{file_label}: unsupported indented mapping or multiline value in field '{key}'"
                    )
                break
            data[key] = items if saw_block_item else ""
            i = j
            continue

        if val_raw.startswith("["):
            data[key] = _parse_inline_list(val_raw, file_label, key)
            i += 1
            continue

        if val_raw.startswith(("|", ">", "{", "}", "&", "*")):
            raise ValueError(
                f"{file_label}: unsupported YAML form in field '{key}': {val_raw!r}"
            )

        data[key] = _unquote_scalar(val_raw, file_label, key)
        i += 1

    return data


def _col_ref_to_index(cell_ref: str) -> int:
    m = _CELL_COL_RE.match(cell_ref.upper())
    if not m:
        return 0
    idx = 0
    for ch in m.group(1):
        idx = idx * 26 + (ord(ch) - ord("A") + 1)
    return idx - 1


def _read_xlsx_inventario_rows(path: Path) -> list[dict[str, str]]:
    """Read sheet `Inventario` from an OOXML `.xlsx` file using only stdlib zipfile + ElementTree."""
    try:
        zf_ctx = zipfile.ZipFile(path, "r")
    except zipfile.BadZipFile as exc:
        raise ValueError(f"invalid .xlsx archive '{path}': {exc}") from exc

    with zf_ctx as zf:
        names = set(zf.namelist())
        if "xl/workbook.xml" not in names or "xl/_rels/workbook.xml.rels" not in names:
            raise ValueError(f"'{path}' is missing xl/workbook.xml or workbook relationships")

        wb_root = ET.fromstring(zf.read("xl/workbook.xml"))
        rel_id: str | None = None
        for sheet in wb_root.findall(f".//{{{_XML_MAIN_NS}}}sheet"):
            if (sheet.attrib.get("name") or "").strip() == "Inventario":
                rel_id = sheet.attrib.get(f"{{{_XML_REL_NS}}}id")
                break
        if not rel_id:
            raise ValueError(f"worksheet 'Inventario' not found in '{path}'")

        rels_root = ET.fromstring(zf.read("xl/_rels/workbook.xml.rels"))
        target: str | None = None
        for rel in rels_root.findall(f".//{{{_XML_PKG_REL_NS}}}Relationship"):
            if rel.attrib.get("Id") == rel_id:
                target = rel.attrib.get("Target")
                break
        if not target:
            raise ValueError(f"relationship '{rel_id}' for sheet 'Inventario' not found in '{path}'")

        sheet_zip_path = target.lstrip("/")
        if not sheet_zip_path.startswith("xl/"):
            sheet_zip_path = f"xl/{sheet_zip_path}"
        if sheet_zip_path not in names:
            raise ValueError(f"sheet target '{sheet_zip_path}' missing in '{path}'")

        shared_strings: list[str] = []
        if "xl/sharedStrings.xml" in names:
            ss_root = ET.fromstring(zf.read("xl/sharedStrings.xml"))
            for si in ss_root.findall(f"{{{_XML_MAIN_NS}}}si"):
                parts = [t.text or "" for t in si.findall(f".//{{{_XML_MAIN_NS}}}t")]
                shared_strings.append("".join(parts))

        sheet_root = ET.fromstring(zf.read(sheet_zip_path))
        grid: list[list[str]] = []
        for row_el in sheet_root.findall(f".//{{{_XML_MAIN_NS}}}sheetData/{{{_XML_MAIN_NS}}}row"):
            row_cells: dict[int, str] = {}
            fallback_col = 0
            for cell in row_el.findall(f"{{{_XML_MAIN_NS}}}c"):
                ref = cell.attrib.get("r", "")
                col_idx = _col_ref_to_index(ref) if ref else fallback_col
                fallback_col = col_idx + 1
                ctype = cell.attrib.get("t", "")
                if ctype == "s":
                    v_el = cell.find(f"{{{_XML_MAIN_NS}}}v")
                    if v_el is not None and v_el.text is not None:
                        s_idx = int(v_el.text.strip())
                        val = shared_strings[s_idx] if 0 <= s_idx < len(shared_strings) else ""
                    else:
                        val = ""
                elif ctype == "inlineStr":
                    val = "".join(t.text or "" for t in cell.findall(f".//{{{_XML_MAIN_NS}}}t"))
                else:
                    v_el = cell.find(f"{{{_XML_MAIN_NS}}}v")
                    val = (v_el.text or "") if v_el is not None else ""
                row_cells[col_idx] = val
            if row_cells:
                max_col = max(row_cells)
                grid.append([row_cells.get(c, "") for c in range(max_col + 1)])

    if not grid:
        raise ValueError(f"sheet 'Inventario' in '{path}' is empty")
    headers = [h.strip() for h in grid[0]]
    rows_out: list[dict[str, str]] = []
    for raw_row in grid[1:]:
        row_dict: dict[str, str] = {}
        for idx, h in enumerate(headers):
            if h:
                row_dict[h] = raw_row[idx] if idx < len(raw_row) else ""
        if any(v.strip() for v in row_dict.values()):
            rows_out.append(row_dict)
    return rows_out


def load_equipment_inventory(inventory_path: Path) -> list[dict[str, Any]]:
    """Load laboratory equipment rows from `.xlsx` (sheet `Inventario`) or `.csv`."""
    if not inventory_path.is_file():
        raise ValueError(f"inventory file does not exist: '{inventory_path}'")

    suffix = inventory_path.suffix.lower()
    if suffix == ".csv":
        with inventory_path.open("r", encoding="utf-8-sig", newline="") as fh:
            reader = csv.DictReader(fh)
            fieldnames = [f.strip() for f in (reader.fieldnames or [])]
            for req in ("ID", "Equipo", "Estado"):
                if req not in fieldnames:
                    raise ValueError(
                        f"inventory CSV '{inventory_path}' missing required header '{req}' "
                        f"(found: {fieldnames})"
                    )
            raw_rows = [
                {(k.strip() if k else ""): (v or "") for k, v in row.items()}
                for row in reader
            ]
    elif suffix == ".xlsx":
        raw_rows = _read_xlsx_inventario_rows(inventory_path)
        if raw_rows:
            keys = set(raw_rows[0].keys())
            for req in ("ID", "Equipo", "Estado"):
                if req not in keys:
                    raise ValueError(
                        f"inventory XLSX '{inventory_path}' sheet 'Inventario' missing required column '{req}'"
                    )
    else:
        raise ValueError(
            f"unsupported inventory format '{suffix}' for '{inventory_path}' (expected .xlsx or .csv)"
        )

    items: list[dict[str, Any]] = []
    seen_ids: dict[str, int] = {}
    for idx, row in enumerate(raw_rows, start=2):
        eq_id = str(row.get("ID") or "").strip()
        eq_name = str(row.get("Equipo") or "").strip()
        estado = str(row.get("Estado") or "").strip()
        if not eq_id and not eq_name:
            continue
        if not eq_id or not eq_name:
            raise ValueError(
                f"inventory '{inventory_path}' row {idx}: both 'ID' and 'Equipo' are required"
            )
        norm_id = _norm_key(eq_id)
        if norm_id in seen_ids:
            raise ValueError(
                f"duplicate equipment ID '{eq_id}' in '{inventory_path}' "
                f"(row {idx}, previously defined at row {seen_ids[norm_id]})"
            )
        seen_ids[norm_id] = idx
        items.append(
            {
                "id": eq_id,
                "equipo": eq_name,
                "estado": estado,
                "available": estado == IN_USE_STATE,
            }
        )
    return items


def compile_registry(protocols_dir: Path, inventory_path: Path) -> dict[str, Any]:
    """Compile SOP markdown files and equipment inventory into a deterministic registry dict."""
    if not protocols_dir.is_dir():
        raise ValueError(f"protocols directory does not exist: '{protocols_dir}'")

    equipment = load_equipment_inventory(inventory_path)
    inventory_sha = _sha256_file(inventory_path)

    sops: list[dict[str, Any]] = []
    ignored: list[dict[str, str]] = []
    seen_ids: dict[str, str] = {}
    source_digests: list[tuple[str, str]] = [("inventory", inventory_sha)]

    for path in sorted(p for p in protocols_dir.rglob("*") if p.is_file()):
        rel = path.relative_to(protocols_dir).as_posix()
        if path.suffix.lower() != ".md":
            ignored.append({"path": rel, "reason": "non_markdown"})
            continue

        text = path.read_text(encoding="utf-8")
        fm = parse_frontmatter(text, rel)
        if fm is None:
            ignored.append({"path": rel, "reason": "missing_frontmatter"})
            continue

        doc_type = fm.get("type")
        if not isinstance(doc_type, str) or doc_type.strip() != "SOP":
            ignored.append({"path": rel, "reason": "not_type_SOP"})
            continue

        sop_id_raw = fm.get("id")
        if isinstance(sop_id_raw, list):
            raise ValueError(f"{rel}: field 'id' must be a scalar string, not a list")
        sop_id = (sop_id_raw or "").strip()
        if not SOP_ID_RE.match(sop_id):
            ignored.append({"path": rel, "reason": "invalid_or_missing_sop_id"})
            continue

        if sop_id in seen_ids:
            raise ValueError(
                f"duplicate SOP id '{sop_id}' in '{rel}' (already registered in '{seen_ids[sop_id]}')"
            )
        seen_ids[sop_id] = rel

        version_raw = fm.get("version")
        if isinstance(version_raw, list):
            raise ValueError(f"{rel}: field 'version' must be a scalar string, not a list")
        version = (version_raw or "").strip()
        if not version or not SEMVER_RE.match(version):
            raise ValueError(
                f"{rel}: invalid or missing SOP field 'version'={version!r} (expected semver x.y.z)"
            )

        estado_raw = fm.get("estado")
        if isinstance(estado_raw, list):
            raise ValueError(f"{rel}: field 'estado' must be a scalar string, not a list")
        estado = (estado_raw or "").strip()
        if estado not in ALLOWED_SOP_STATES:
            raise ValueError(
                f"{rel}: invalid field 'estado'={estado!r} (expected one of {ALLOWED_SOP_STATES})"
            )

        modelo_raw = fm.get("modelo")
        if modelo_raw is None or modelo_raw == "":
            modelo: list[str] = []
        elif isinstance(modelo_raw, list):
            modelo = [m.strip() for m in modelo_raw if m.strip()]
        else:
            modelo = [modelo_raw.strip()] if modelo_raw.strip() else []

        equipos_raw = fm.get("equipos")
        if equipos_raw is None or equipos_raw == "":
            equipos: list[str] = []
        elif isinstance(equipos_raw, list):
            equipos = [e.strip() for e in equipos_raw if e.strip()]
        else:
            equipos = [equipos_raw.strip()] if equipos_raw.strip() else []

        digest = _sha256_file(path)
        source_digests.append((rel, digest))
        sops.append(
            {
                "id": sop_id,
                "version": version,
                "estado": estado,
                "modelo": modelo,
                "equipos": equipos,
                "path": rel,
                "sha256": digest,
            }
        )

    sops.sort(key=lambda item: item["id"])
    ignored.sort(key=lambda item: item["path"])
    sources_sha256 = canonical_sha256_hex({"sources": source_digests})

    return {
        "schema_version": REGISTRY_SCHEMA_VERSION,
        "version": REGISTRY_SEMVER,
        "descriptor_only": True,
        "in_silico_only": True,
        "purchasing_enabled": False,
        "sources_sha256": sources_sha256,
        "inventory_sha256": inventory_sha,
        "sops": sops,
        "ignored": ignored,
        "equipment": equipment,
    }


def validate_registry_schema(registry: dict[str, Any]) -> list[str]:
    """Validate a compiled registry dictionary against the v1.3 JSON Schema."""
    schema = json.loads(default_registry_schema_path().read_text(encoding="utf-8"))
    if Draft202012Validator is not None:
        validator = Draft202012Validator(schema)
        return [
            f"{'.'.join(str(p) for p in err.path) or '<root>'}: {err.message}"
            for err in sorted(validator.iter_errors(registry), key=lambda e: list(e.path))
        ]
    return [f"{p or '<root>'}: {m}" for p, m in _fallback_validate(registry, schema, schema)]


def is_path_inside_git_repo(out_path: Path) -> bool:
    """Return True if `out_path` falls inside this repository or any enclosing git worktree."""
    resolved = out_path.resolve(strict=False)
    repo_root = Path(__file__).resolve().parents[2].resolve()
    try:
        resolved.relative_to(repo_root)
        return True
    except ValueError:
        pass
    for parent in (resolved, *resolved.parents):
        if (parent / ".git").exists():
            return True
    return False


def write_registry(registry: dict[str, Any], out_path: Path) -> Path:
    """Validate and write compiled registry JSON to an explicit path outside the repository."""
    if is_path_inside_git_repo(out_path):
        raise ValueError(
            f"refusing to write compiled registry inside a git repository: '{out_path}'"
        )
    errors = validate_registry_schema(registry)
    if errors:
        raise ValueError(f"compiled registry failed schema validation: {'; '.join(errors)}")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(
        json.dumps(registry, indent=2, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )
    return out_path


def _norm_key(text: str) -> str:
    return text.strip().casefold()


def check_protocol_pnt(
    pnt: dict[str, Any],
    registry: dict[str, Any],
    *,
    strict: bool = False,
) -> dict[str, Any]:
    """Cross-check a `ProtocolPNT` JSON object against a compiled SOP & equipment registry."""
    sop_id = str(pnt.get("id") or "").strip()
    pnt_version = str(pnt.get("version") or "").strip()
    sops_by_id = {s["id"]: s for s in registry.get("sops", [])}
    sop_entry = sops_by_id.get(sop_id)

    warnings: list[str] = []
    errors: list[str] = []
    version_match: bool | None = None

    if sop_entry is None:
        sop_status = "missing"
        errors.append(f"SOP '{sop_id}' not found in compiled registry")
    else:
        sop_status = str(sop_entry["estado"])
        if sop_status == "obsoleto":
            msg = f"SOP '{sop_id}' has estado 'obsoleto'"
            if strict:
                errors.append(msg)
            else:
                warnings.append(msg)
        elif sop_status in ("borrador", "revision"):
            warnings.append(f"SOP '{sop_id}' is in non-final estado '{sop_status}'")

        sop_version = str(sop_entry.get("version") or "").strip()
        version_match = pnt_version == sop_version
        if not version_match:
            ver_msg = (
                f"ProtocolPNT version '{pnt_version}' does not match registered SOP "
                f"'{sop_id}' version '{sop_version}'"
            )
            if strict:
                errors.append(ver_msg)
            else:
                warnings.append(ver_msg)

    inv_by_id: dict[str, dict[str, Any]] = {}
    inv_by_name: dict[str, list[dict[str, Any]]] = {}
    for eq in registry.get("equipment", []):
        inv_by_id[_norm_key(str(eq["id"]))] = eq
        inv_by_name.setdefault(_norm_key(str(eq["equipo"])), []).append(eq)

    cited_equipment = pnt.get("equipment")
    if not isinstance(cited_equipment, list):
        raise ValueError("ProtocolPNT field 'equipment' must be a list of strings")

    cleaned_equipment = [str(item) for item in cited_equipment if str(item).strip()]
    equipment_results: list[dict[str, Any]] = []
    all_available = True
    if not cleaned_equipment:
        all_available = False
        errors.append("ProtocolPNT must cite at least one equipment item")

    for label in cleaned_equipment:
        key = _norm_key(label)
        matched = inv_by_id.get(key)
        if matched is None:
            candidates = inv_by_name.get(key)
            if candidates:
                matched = next((u for u in candidates if u["available"]), candidates[0])
        if matched is None:
            all_available = False
            equipment_results.append(
                {
                    "cited": label,
                    "equipment_status": "missing_or_unavailable",
                    "reason": "not_found",
                    "matched_id": None,
                    "matched_equipo": None,
                    "inventory_estado": None,
                }
            )
            if strict:
                errors.append(f"equipment '{label}' not found in inventory")
            else:
                warnings.append(f"equipment '{label}' not found in inventory")
        elif not matched["available"]:
            all_available = False
            equipment_results.append(
                {
                    "cited": label,
                    "equipment_status": "missing_or_unavailable",
                    "reason": "not_in_use",
                    "matched_id": matched["id"],
                    "matched_equipo": matched["equipo"],
                    "inventory_estado": matched["estado"],
                }
            )
            msg = (
                f"equipment '{label}' (matched {matched['id']}) has Estado "
                f"'{matched['estado']}' (required '{IN_USE_STATE}')"
            )
            if strict:
                errors.append(msg)
            else:
                warnings.append(msg)
        else:
            equipment_results.append(
                {
                    "cited": label,
                    "equipment_status": "available",
                    "reason": "in_use",
                    "matched_id": matched["id"],
                    "matched_equipo": matched["equipo"],
                    "inventory_estado": matched["estado"],
                }
            )

    overall_eq_status = "available" if all_available else "missing_or_unavailable"
    ok = len(errors) == 0

    return {
        "ok": ok,
        "strict": strict,
        "descriptor_only": True,
        "purchasing_enabled": False,
        "sop_id": sop_id,
        "sop_status": sop_status,
        "sop_version": sop_entry["version"] if sop_entry else None,
        "pnt_version": pnt_version,
        "version_match": version_match,
        "equipment_status": overall_eq_status,
        "equipment_results": equipment_results,
        "warnings": warnings,
        "errors": errors,
        "sources_sha256": registry.get("sources_sha256"),
    }
