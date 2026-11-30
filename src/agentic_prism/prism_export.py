"""Save editable Prism data tables and read them back before publishing a new file."""

from decimal import Decimal, InvalidOperation
import os
from pathlib import Path
from tempfile import TemporaryDirectory

from .prism_export_model import PrismTable, table_from_csv, tables_from_run
from .prism_import import KNOWN_CELL_FLAGS, MAX_CELLS, MAX_COLUMNS, read_prism


def _expected_columns(table):
    if table.row_titles:
        yield "row_title", None, 0, table.row_titles
    if table.x:
        yield "x", table.x_title, 0, table.x
    for series in table.series:
        for index, values in enumerate(series.columns):
            yield "y", series.title, index, values


def _plain_title(title):
    return title.get("string") if isinstance(title, dict) else title


def _native_values(sheet, column):
    index = column["index"]
    return [row[index] if index < len(row) else "" for row in sheet["raw_rows"]]


def _same_native_number(actual, expected):
    # Prism may serialize a binary double with 15 significant decimal digits.
    try:
        a, b = Decimal(actual), Decimal(expected)
        return a.is_finite() and abs(a - b) <= abs(b) * Decimal("5e-15")
    except InvalidOperation:
        return False


def _verify_native_column(table, column, kind):
    allowed = {"row_title": {"text"}, "x": {"y_single"}, "y": {"y_single", "y_replicates"}}
    rep = column["replicate_metadata"]
    if (column["declared_format"] not in allowed[kind] or rep.get("@class") != "DriverReplicate"
            or rep.get("valueType") != ("string" if kind == "row_title" else "real")
            or column["exclusion_status"] in {"invalid_metadata", "partial", "resource_limit"}):
        raise ValueError(f"Unexpected native column properties in {table.title!r}")
    permitted_flags = KNOWN_CELL_FLAGS - {"EXCLUDED", "CENSORED", "SECTION_TITLE", "NOEDIT"}
    flags = [rep.get("commonAttributes", [])]
    for change in rep.get("cellAttributes", []):
        if not isinstance(change, dict) or set(change) != {"rows", "attributes"}:
            raise ValueError(f"Unrecognized native cell attributes in {table.title!r}")
        flags.append(change["attributes"])
    if any(not isinstance(items, list) or not permitted_flags.issuperset(items) for items in flags):
        raise ValueError(f"Unexpected native cell flag in {table.title!r}")


def _verify_table(table, sheet, native):
    expected_columns = list(_expected_columns(table))
    columns = sheet["columns"]
    xml_kinds = {"RowTitlesColumn": "row_title", "XColumn": "x", "YColumn": "y"}
    if native:
        # Prism can save a blank default row-titles dataset even if none was supplied.
        if (not table.row_titles and columns and columns[0]["kind"] == "row_title"
                and not any(_native_values(sheet, columns[0]))):
            columns = columns[1:]
        meta = sheet["table_metadata"]
        expected_reps = len(table.series[0].columns)
        y_formats = {"y_replicates"} if expected_reps > 1 else {"y_single", "y_replicates"}
        if (meta.get("format") != ("xy" if table.x else "column") or sheet["virtual_columns"]
                or meta.get("dataFormat") not in y_formats
                or (table.x and meta.get("xDataSetFormat") != "y_single")
                or meta.get("replicatesCount", expected_reps) != expected_reps):
            raise ValueError(f"Unexpected native table layout in {table.title!r}")
        if sheet["observed_rows"] is None or sheet["observed_rows"] < len(table.series[0].columns[0]):
            raise ValueError(f"Missing source rows in native table {table.title!r}")
    else:
        meta = sheet["table_metadata"]
        if (meta.get("TableType") != ("XY" if table.x else "OneWay")
                or meta.get("XFormat") != ("numbers" if table.x else "none")
                or meta.get("YFormat") not in ({"replicates"} if table.x else {None, "replicates"})
                or int(meta.get("Replicates", "1")) != len(table.series[0].columns)):
            raise ValueError(f"Unexpected XML table layout in {table.title!r}")
        for alternate in sheet["alternate_x_columns"]:
            if ([v["raw_text"] for v in alternate["values"]] != [x or "" for x in table.x]
                    or any(v["excluded"] is not False for v in alternate["values"])):
                raise ValueError(f"Unexpected alternate X values in {table.title!r}")
    if len(columns) != len(expected_columns):
        raise ValueError(f"Exported subcolumn count differs in {table.title!r}")

    for column, (kind, title, subcolumn, expected) in zip(columns, expected_columns):
        actual_kind = column["kind"] if native else xml_kinds.get(column["kind"])
        if (actual_kind != kind or column["subcolumn_index"] != subcolumn
                or (kind != "row_title" and _plain_title(column["title"]) != title)):
            raise ValueError(f"Exported column label or position differs in {table.title!r}, {title!r}")
        if native:
            _verify_native_column(table, column, kind)
            actual = _native_values(sheet, column)
        else:
            actual = [cell["raw_text"] for cell in column["values"]]
            if any(cell["excluded"] is not False for cell in column["values"]):
                raise ValueError(f"Unexpected exclusion in {table.title!r}")
        if any(actual[len(expected):]) or (not native and len(actual) != len(expected)):
            raise ValueError(f"Exported row count differs in {table.title!r}, {title!r}")
        for index, value in enumerate(expected):
            saved = actual[index] if index < len(actual) else ""
            if saved == (value or ""):
                continue
            if native and kind != "row_title" and saved and value and _same_native_number(saved, value):
                continue
            raise ValueError(f"Exported cell differs in {table.title!r}, {kind} {title!r}, "
                             f"subcolumn {subcolumn + 1}, row {index + 1}")


def verify_export(path: Path, tables: list[PrismTable], fmt: str, *, ordered=True):
    project = read_prism(path)
    if project["format"] != fmt:
        raise ValueError(f"Requested {fmt} but found a {project['format']} file")
    sheets = [sheet for sheet in project["tables"] if sheet["kind"] == "input_data"]
    if not ordered:
        tables = sorted(tables, key=lambda table: table.title)
        sheets.sort(key=lambda sheet: _plain_title(sheet["title"]) or "")
    if [_plain_title(s["title"]) for s in sheets] != [t.title for t in tables]:
        raise ValueError("Exported data sheet names, number or order differ from the source")
    for table, sheet in zip(tables, sheets):
        _verify_table(table, sheet, fmt == "prism")
    return project["source"]["sha256"]


def source_tables(*, run=None, csv_path=None, title=None, x_column=None,
                  y_columns=None, row_title_column=None):
    if (run is None) == (csv_path is None):
        raise ValueError("Supply exactly one saved run or CSV")
    if run is not None:
        if any(v is not None for v in (title, x_column, y_columns, row_title_column)):
            raise ValueError("Column and title options apply only with --csv")
        return tables_from_run(run)
    name = Path(csv_path).stem if title is None else title
    return [table_from_csv(csv_path, title=name, x_column=x_column,
                           y_columns=y_columns, row_title_column=row_title_column)]


def export_prism(output: Path, *, run=None, csv_path=None, title=None, x_column=None,
                 y_columns=None, row_title_column=None, template=None, prism_app=None):
    output = Path(output).absolute()
    fmt = output.suffix.lower().lstrip(".")
    if fmt not in {"prism", "pzfx"}:
        raise ValueError("Choose an output filename ending in .prism or .pzfx")
    if prism_app is not None and fmt != "prism":
        raise ValueError("--prism-app applies only to .prism output")
    if os.path.lexists(output):
        raise FileExistsError(f"Choose a new output filename: {output}")
    if run is not None and output.resolve().is_relative_to(Path(run).resolve()):
        raise ValueError("Save the project outside the source run directory")
    tables = source_tables(run=run, csv_path=csv_path, title=title, x_column=x_column,
                           y_columns=y_columns, row_title_column=row_title_column)
    widths = [len(list(_expected_columns(table))) for table in tables]
    if max(widths) > MAX_COLUMNS or sum(w * len(t.series[0].columns[0]) for w, t in zip(widths, tables)) > MAX_CELLS:
        raise ValueError("Export exceeds the maximum project size supported by read-back verification")
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".prism-export-", dir=output.parent) as tempdir:
        staged = Path(tempdir) / output.name
        if fmt == "pzfx":
            from .prism_xml_export import write_xml
            write_xml(staged, tables, template=template)
        else:
            from .prism_native_export import write_native
            write_native(staged, tables, template=template, prism_app=prism_app)
        digest = verify_export(staged, tables, fmt, ordered=template is None)
        # Publish only a verified, complete file. Concurrent requests cannot overwrite it.
        if os.name == "nt":
            # Windows rename refuses an existing destination, including on volumes without hard links.
            os.rename(staged, output)
        else:
            os.link(staged, output)
    return {"output": str(output), "format": fmt, "data_tables": len(tables),
            "verification": "data_sheets_read_back", "sha256": digest}
