"""Write plain-data PZFX or replace matching data in a user-supplied Prism template."""

from __future__ import annotations

import base64
from pathlib import Path
import xml.etree.ElementTree as ET

from . import __version__
from .prism_export_model import PrismTable
from .prism_import import _NoDTD, _read_source

PRISM_NS = "http://graphpad.com/prism/Prism.htm"
_DT = "{urn:schemas-microsoft-com:datatypes}dt"
_VERSION_ATTRS = {"CreatedByProgram", "CreatedByVersion", "RegisteredTo", "Login", "DateTime", "MinVersion"}
_STYLE = {"Font", "B", "b", "I", "i", "U", "u", "SUP", "sup", "SUB", "sub", "TextAlign", "LineStyles", "BR", "br"}
_COL_ATTRS = {"Width", "Decimals", "Scientific", "Subcolumns", "ID"}

# Only data and passive project metadata in the supported Prism XML 5.00 profile.
# Scripts, external template references, ambiguous alternate X, named replicates and
# unsupported table structures must never be silently carried into an export.
_ROOT = "GraphPadPrismFile"
_CHILDREN = {
    _ROOT: {"Created", "InfoSequence", "Info", "TableSequence", "Table", "Title", "TemplateDescription", "Template"},
    "Created": {"OriginalVersion", "MostRecentVersion"},
    "InfoSequence": {"Ref"}, "TableSequence": {"Ref"},
    "Info": {"Title", "Notes", "Constant"}, "Constant": {"Name", "Value"},
    "Table": {"Title", "RowTitlesColumn", "XColumn", "XAdvancedColumn", "YColumn"},
    "RowTitlesColumn": {"Subcolumn"},
    **{tag: {"Title", "Subcolumn"} for tag in ("XColumn", "XAdvancedColumn", "YColumn")},
    "Subcolumn": {"d"},
    **{tag: _STYLE for tag in {"d", "Title", "Notes", "Name", "Value"} | _STYLE},
}
_ATTRS = {
    _ROOT: {"PrismXMLVersion", "CreatedByPrismVersion", "LowestVersionThatCanOpen"},
    "OriginalVersion": _VERSION_ATTRS, "MostRecentVersion": _VERSION_ATTRS,
    "InfoSequence": {"Selected"}, "TableSequence": {"Selected"}, "Ref": {"ID", "Selected"},
    "Table": {"ID", "XFormat", "YFormat", "Replicates", "TableType", "EVFormat", "Icon", "Highlighted", "HighlightColor"},
    "Info": {"ID", "Icon", "Highlighted", "HighlightColor"},
    "RowTitlesColumn": {"Width", "ID"}, "XColumn": _COL_ATTRS, "YColumn": _COL_ATTRS,
    "XAdvancedColumn": _COL_ATTRS | {"Version"},
    "d": {"Excluded"}, "Template": {_DT}, "Font": {"Face", "Color", "Size"},
    "TextAlign": {"align"}, "LineStyles": {"align", "spacing"},
}


class _TemplateParser(_NoDTD):
    def pi(self, target, text):
        raise ValueError(f"Unsupported PZFX processing instruction: {target}")


def _read_template(template):
    try:
        root = ET.fromstring(_read_source(template), parser=ET.XMLParser(target=_TemplateParser()))
    except ET.ParseError as exc:
        raise ValueError(f"Invalid PZFX template XML: {exc}") from exc
    if root.tag not in {_ROOT, f"{{{PRISM_NS}}}{_ROOT}"} or root.get("PrismXMLVersion") != "5.00":
        raise ValueError("Expected a GraphPad PZFX template with PrismXMLVersion 5.00")
    namespace = f"{{{PRISM_NS}}}" if root.tag.startswith("{") else ""
    for node in root.iter():
        if namespace and not node.tag.startswith(namespace):
            raise ValueError(f"Unsupported PZFX template namespace: {node.tag}")
        node.tag = node.tag.removeprefix(namespace)
        if set(node.attrib) - _ATTRS.get(node.tag, set()):
            raise ValueError(f"Unsupported PZFX template attributes on {node.tag}")
        for child in node:
            if child.tag.removeprefix(namespace) not in _CHILDREN.get(node.tag, set()):
                raise ValueError(f"Unsupported PZFX template element {child.tag} in {node.tag}")
        if node.tag == "d" and node.get("Excluded", "0") not in {"0", "false"}:
            raise ValueError("Template contains excluded cells; use a template without exclusions")
        if node.tag == "Template":
            if node.get(_DT, "bin.base64") != "bin.base64" or not (node.text or "").strip():
                raise ValueError("Expected a nonempty base64 PZFX Template payload")
            try:
                base64.b64decode("".join(node.text.split()), validate=True)
            except ValueError as exc:
                raise ValueError("Invalid base64 PZFX Template payload") from exc
    for tag in ("Created", "InfoSequence", "Title", "Template", "TemplateDescription"):
        if len(root.findall(tag)) > 1:
            raise ValueError(f"Duplicate {tag} in PZFX template")
    if namespace:
        # Use the original default namespace without mutating ElementTree's
        # process-wide namespace registry (which the reader also uses).
        root.set("xmlns", PRISM_NS)
    return root


def _new_project(tables):
    root = ET.Element(_ROOT, {"xmlns": PRISM_NS, "PrismXMLVersion": "5.00"})
    ET.SubElement(ET.SubElement(root, "Created"), "OriginalVersion",
                  CreatedByProgram="AgenticPrism", CreatedByVersion=__version__)
    seq = ET.SubElement(root, "TableSequence")
    for index, table in enumerate(tables):
        key = f"Table{index}"
        ET.SubElement(seq, "Ref", ID=key)
        attributes = {"ID": key, "XFormat": "none", "TableType": "OneWay"}
        if table.x_title is not None:
            attributes.update(XFormat="numbers", YFormat="replicates", TableType="XY",
                              Replicates=str(len(table.series[0].columns)))
        sheet = ET.SubElement(root, "Table", attributes)
        ET.SubElement(sheet, "Title").text = table.title
        if table.row_titles:
            _fill_column(ET.SubElement(sheet, "RowTitlesColumn"), [table.row_titles])
        if table.x_title is not None:
            _new_column(sheet, "XColumn", table.x_title, [table.x])
        for series in table.series:
            _new_column(sheet, "YColumn", series.title, series.columns)
    return root


def _fill_column(column, data):
    for subcolumn in column.findall("Subcolumn"):
        column.remove(subcolumn)
    for values in data:
        sub = ET.SubElement(column, "Subcolumn")
        for value in values:
            ET.SubElement(sub, "d").text = value


def _new_column(sheet, kind, title, columns):
    column = ET.SubElement(sheet, kind, Subcolumns=str(len(columns)))
    ET.SubElement(column, "Title").text = title
    _fill_column(column, columns)


def _title(node):
    titles = node.findall("Title")
    if len(titles) != 1:
        raise ValueError(f"Template {node.tag} requires one title to match the source")
    return "".join(titles[0].itertext())


def _replace_column(column, title, values):
    if _title(column) != title:
        raise ValueError(f"Template {column.tag} title/order differs from source column {title!r}")
    count = len(values)
    if column.get("Subcolumns", str(count)) != str(count) or len(column.findall("Subcolumn")) != count:
        raise ValueError(f"Template subcolumn count differs for {title!r}")
    _fill_column(column, values)


def _replace_sheet(sheet, table):
    xy = table.x_title is not None
    replicates = str(len(table.series[0].columns))
    if (sheet.get("TableType") != ("XY" if xy else "OneWay")
            or sheet.get("XFormat") != ("numbers" if xy else "none")
            or sheet.get("YFormat") not in ({"replicates"} if xy else {None, "replicates"})
            or sheet.get("Replicates", "1") != replicates):
        raise ValueError(f"Template table type, X/Y format or replicate count differs for {table.title!r}")
    xs, ys = sheet.findall("XColumn"), sheet.findall("YColumn")
    rows, alternate = sheet.findall("RowTitlesColumn"), sheet.findall("XAdvancedColumn")
    if len(xs) != int(xy) or len(ys) != len(table.series) or len(rows) > 1 or len(alternate) > int(xy):
        raise ValueError(f"Template column layout differs for {table.title!r}")
    # Matching titles preserve rich-text headers and the identities used by
    # linked drawings/analyses. Only the old data is replaced.
    if rows:
        if len(rows[0].findall("Subcolumn")) > 1:
            raise ValueError("Unsupported template row-title layout")
        _fill_column(rows[0], [table.row_titles] if table.row_titles else [])
    elif table.row_titles:
        column = ET.Element("RowTitlesColumn")
        sheet.insert(list(sheet).index(xs[0] if xs else ys[0]), column)
        _fill_column(column, [table.row_titles])
    if xy:
        if alternate:
            # Prism also stores dates, series, and error columns here. Only
            # update a documented Version 1 copy with identical stored numbers.
            primary = ["".join(d.itertext()) for d in xs[0].findall("Subcolumn/d")]
            mirror = ["".join(d.itertext()) for d in alternate[0].findall("Subcolumn/d")]
            if alternate[0].get("Version") != "1" or primary != mirror:
                raise ValueError("Template contains an unverified alternate X representation")
            _replace_column(alternate[0], table.x_title, [table.x])
        _replace_column(xs[0], table.x_title, [table.x])
    for column, series in zip(ys, table.series, strict=True):
        _replace_column(column, series.title, series.columns)


def _fill_template(template, tables):
    root = _read_template(template)
    sheets = root.findall("Table")
    ids = [sheet.get("ID") for sheet in sheets]
    sequences = root.findall("TableSequence")
    if (len(sequences) != 1 or not all(ids) or len(set(ids)) != len(ids)
            or sorted(ref.get("ID", "") for ref in sequences[0]) != sorted(ids)):
        raise ValueError("Template requires a TableSequence referencing every unique table ID exactly once")
    by_title = {table.title: table for table in tables}
    if len(sheets) != len(by_title) or {_title(sheet) for sheet in sheets} != set(by_title):
        raise ValueError("Template table titles must match all exported tables exactly once")
    for sheet in sheets:
        _replace_sheet(sheet, by_title[_title(sheet)])
    return root


def write_xml(path: Path, tables: list[PrismTable], template: Path | None = None):
    """Write validated Column or numeric XY tables with the Prism 6–8 size limits."""
    if not tables or len(tables) > 500 or len({t.title for t in tables}) != len(tables):
        raise ValueError("PZFX export requires 1–500 uniquely titled data tables")
    for table in tables:
        if len(table.series) > 256 or len(table.series[0].columns) > 256:
            raise ValueError("PZFX export supports up to 256 datasets and 256 replicate subcolumns per sheet")
    if template is None:
        root = _new_project(tables)
    else:
        if Path(template).suffix.lower() != ".pzfx":
            raise ValueError("The PZFX template must have the .pzfx extension")
        if path.exists() and path.samefile(template):
            raise ValueError("The template and output must be different files")
        root = _fill_template(template, tables)
    # XML end-of-line normalization changes literal CRs on read. Character
    # references preserve labels that contain embedded CR or CRLF.
    payload = ET.tostring(root, encoding="utf-8", xml_declaration=True)
    path.write_bytes(payload.replace(b"\r", b"&#13;"))
