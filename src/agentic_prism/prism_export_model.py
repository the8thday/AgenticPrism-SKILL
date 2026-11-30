"""Numeric data sheets for Prism export. Donor curves use verified, saved artifacts."""

import csv
from collections import defaultdict
from collections.abc import Sequence
from dataclasses import dataclass
from decimal import Decimal
import hashlib
import io
import json
import math
from pathlib import Path
import re

from .prism_import import MAX_CELLS, MAX_COLUMNS


Cell = str | None
_NUMBER = re.compile(r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?")
_INVALID_TEXT = re.compile(
    r"[^\x09\x0a\x0d\x20-\ud7ff\ue000-\ufffd\U00010000-\U0010ffff]"
)
_ARMS = ("reference", "candidate")


def _label(value, role):
    if not isinstance(value, str) or not value.strip() or _INVALID_TEXT.search(value):
        raise ValueError(
            f"Invalid {role}: expected nonempty text representable in Prism"
        )


def _numeric(values):
    if not isinstance(values, tuple):
        raise ValueError("Supply numeric columns as tuples")
    for value in values:
        if value is None:
            continue
        if (
            not isinstance(value, str)
            or _INVALID_TEXT.search(value)
            or not _NUMBER.fullmatch(value.strip())
            or not math.isfinite(float(value))
        ):
            raise ValueError(
                f"Expected a finite numeric value or an empty cell, found {value!r}"
            )


@dataclass(frozen=True)
class PrismSeries:
    title: str
    columns: tuple[tuple[Cell, ...], ...]

    def __post_init__(self):
        _label(self.title, "data set title")
        if not isinstance(self.columns, tuple) or not self.columns:
            raise ValueError("A data set requires at least one numeric subcolumn")
        for column in self.columns:
            _numeric(column)


@dataclass(frozen=True)
class PrismTable:
    title: str
    x_title: str | None
    x: tuple[Cell, ...]
    row_titles: tuple[Cell, ...]
    series: tuple[PrismSeries, ...]

    def __post_init__(self):
        _label(self.title, "table title")
        _numeric(self.x)
        if self.x_title is not None:
            _label(self.x_title, "X title")
        if bool(self.x) != (self.x_title is not None):
            raise ValueError("An XY table requires both an X title and an X column")
        if (
            not isinstance(self.series, tuple)
            or not self.series
            or not all(isinstance(s, PrismSeries) for s in self.series)
        ):
            raise ValueError("A table requires a tuple of numeric data sets")
        if len({s.title for s in self.series}) != len(self.series):
            raise ValueError("Duplicate data set titles")
        if not isinstance(self.row_titles, tuple):
            raise ValueError("Supply row titles as a tuple")
        for label in self.row_titles:
            if label is not None:
                _label(label, "row title")
        n_rows = len(self.series[0].columns[0])
        replicates = len(self.series[0].columns)
        _check_size(
            n_rows,
            sum(len(s.columns) for s in self.series)
            + bool(self.x)
            + bool(self.row_titles),
        )
        if not n_rows or any(len(c) != n_rows for s in self.series for c in s.columns):
            raise ValueError("All data subcolumns must have the same nonzero row count")
        if (self.row_titles and len(self.row_titles) != n_rows) or (
            self.x and len(self.x) != n_rows
        ):
            raise ValueError("Row titles and X values must align with data rows")
        if any(len(s.columns) != replicates for s in self.series) or (
            not self.x and replicates != 1
        ):
            raise ValueError(
                "Replicate subcolumns require a common replicate count in an XY table"
            )


def _check_size(n_rows, n_columns):
    if n_columns > MAX_COLUMNS or n_rows * n_columns > MAX_CELLS:
        raise ValueError("Prism table exceeds the supported cell or column limit")


def _csv_rows(stream, *, preserve_blank_records=False):
    reader = csv.reader(stream, strict=True)
    try:
        headers = next(reader, [])
        if (
            not headers
            or any(not h.strip() for h in headers)
            or len(set(headers)) != len(headers)
        ):
            raise ValueError("CSV requires nonempty, unique column headers")
        rows = []
        for row in reader:
            if not row:
                # The donor analyzer skips blank lines. In an explicit CSV export, keep
                # the empty row so later measurements retain their row positions.
                if not preserve_blank_records:
                    continue
                row = [""] * len(headers)
            if len(row) != len(headers):
                raise ValueError(
                    f"CSV record ending on line {reader.line_num} has the wrong number of columns"
                )
            rows.append(dict(zip(headers, row)))
    except csv.Error as exc:
        raise ValueError(f"Invalid CSV at line {reader.line_num}: {exc}") from exc
    if not rows:
        raise ValueError("CSV requires at least one data row")
    return headers, rows


def table_from_csv(
    path,
    *,
    title: str,
    y_columns: Sequence[str],
    x_column: str | None = None,
    row_title_column: str | None = None,
) -> PrismTable:
    """Copy expressly selected CSV columns. Only empty numeric fields denote missing values."""
    if isinstance(y_columns, str) or not y_columns:
        raise ValueError("Select at least one Y column")
    selected = [*y_columns, *[c for c in (x_column, row_title_column) if c is not None]]
    if len(set(selected)) != len(selected):
        raise ValueError("X, Y and row title selections must be distinct")
    with Path(path).open(encoding="utf-8-sig", newline="") as stream:
        headers, rows = _csv_rows(stream, preserve_blank_records=True)
    if missing := set(selected).difference(headers):
        raise ValueError(f"Missing selected CSV columns: {sorted(missing)}")
    _check_size(len(rows), len(selected))

    def values(key):
        return tuple(row[key] or None for row in rows)

    return PrismTable(
        title,
        x_column,
        values(x_column) if x_column else (),
        values(row_title_column) if row_title_column else (),
        tuple(PrismSeries(key, (values(key),)) for key in y_columns),
    )


def _one(title, values):
    """Preserve JSON number tokens from the saved result; keep missing cells empty."""
    return PrismSeries(
        title, (tuple(None if value is None else str(value) for value in values),)
    )


def _observed_tables(rows, design):
    roles = {design[arm]: arm for arm in _ARMS}
    cells = defaultdict(lambda: defaultdict(list))
    doses = defaultdict(dict)
    well_index = []
    for row in rows:
        donor, drug = row["donor_id"], row["drug"]
        role = roles.get(drug)
        if role is None:
            raise ValueError(f"Source drug {drug!r} is absent from the verified design")
        dose = Decimal(row["concentration"])
        doses[donor].setdefault(dose, row["concentration"])
        cell = cells[donor][dose, role]
        cell.append(row["response"])
        well_index.append((donor, dose, len(cell)))
    x_title = f"Concentration ({design['concentration_unit']})"
    tables, row_numbers = [], {}
    for donor, donor_cells in cells.items():
        levels = sorted(doses[donor])
        row_numbers[donor] = {dose: i for i, dose in enumerate(levels, 1)}
        replicates = max(map(len, donor_cells.values()))
        _check_size(len(levels), len(_ARMS) * replicates + 1)
        series = []
        for arm in _ARMS:
            # Padding preserves where a well was absent in the observed dose/arm grid.
            padded = []
            for level in levels:
                values = donor_cells.get((level, arm), [])
                padded.append(values + [None] * (replicates - len(values)))
            series.append(PrismSeries(design[arm], tuple(zip(*padded))))
        tables.append(
            PrismTable(
                f"Observed wells - {donor}",
                x_title,
                tuple(doses[donor][k] for k in levels),
                (),
                tuple(series),
            )
        )
    keys = ("donor_id", "day", "plate_id", "well_id", "drug")
    # JSON arrays keep source identifiers reversible, including quotes and delimiters.
    labels = tuple(
        json.dumps([row[key] for key in keys], ensure_ascii=False) for row in rows
    )
    tables.append(
        PrismTable(
            "Source well index",
            None,
            (),
            labels,
            (
                _one(
                    "Observed table row",
                    (row_numbers[d][level] for d, level, _ in well_index),
                ),
                _one("Replicate subcolumn", (rep for _, _, rep in well_index)),
                _one(x_title, (row["concentration"] for row in rows)),
                _one(
                    f"Observed response ({design['response_unit']})",
                    (row["response"] for row in rows),
                ),
            ),
        )
    )
    return tables


def _prediction_tables(result, design):
    if not any(
        result["primary"][key]["status"] == "reported"
        for key in ("ec50_ratio", "emax_difference")
    ):
        return []
    grids = {}
    for row in result["curve_grid"]:
        cells = grids.setdefault(row["donor_id"], {})
        dose = row["concentration"]
        key = (dose, row["arm"])
        if key in cells or row["arm"] not in _ARMS:
            raise ValueError("Invalid saved donor curve grid")
        cells[key] = row["predicted"]
    tables = []
    for donor, cells in grids.items():
        levels = sorted({dose for dose, _ in cells})
        series = tuple(
            _one(design[arm], (cells.get((dose, arm)) for dose in levels))
            for arm in _ARMS
        )
        tables.append(
            PrismTable(
                f"Conditional fitted response - {donor}",
                f"Concentration ({design['concentration_unit']})",
                tuple(map(str, levels)),
                (),
                series,
            )
        )
    return tables


def _result_tables(result, design, notes):
    primary = result["primary"]
    observed = primary["observed_dose_difference"]
    unit = design["response_unit"]
    outcomes = [
        ("EC50 ratio (candidate/reference)", primary["ec50_ratio"]),
        (
            f"Emax difference (candidate - reference, {unit})",
            primary["emax_difference"],
        ),
        (
            "Donor SD of log EC50 (natural-log fold shift)",
            primary["donor_variability"]["sd_log_ec50"],
        ),
        (f"Donor SD of Emax ({unit})", primary["donor_variability"]["sd_emax"]),
        (f"Observed-dose paired difference (candidate - reference, {unit})", observed),
    ]
    labels, estimates, lower, upper = [], [], [], []
    for title, endpoint in outcomes:
        status = endpoint["status"]
        labels.append(f"{title} [{status}]")
        report = status in {"reported", "descriptive"}
        estimates.append(endpoint["estimate"] if report else None)
        ci = (endpoint.get("ci95") if report else None) or (None, None)
        lower.append(ci[0])
        upper.append(ci[1])
        notes.extend(f"{title} [{status}]: {reason}" for reason in endpoint["reasons"])
    tables = [
        PrismTable(
            "Saved endpoint estimates",
            None,
            (),
            tuple(labels),
            (
                _one("Estimate", estimates),
                _one("95% CI lower", lower),
                _one("95% CI upper", upper),
            ),
        )
    ]
    details = (
        "concentration",
        "method",
        "df",
        "n_donors",
        "n_paired",
        "missing_donors",
        "counts",
    )
    for key in details:
        if key in observed:
            notes.append(f"Observed-dose paired difference / {key}: {observed[key]}")
    paired = {row["donor_id"]: row for row in result["observed_donor_differences"]}
    if paired:
        notes.append(
            "The observed-pairs sheet contains saved measured pairs. The status in its title "
            "applies to the overall paired contrast. Missing pairs have blank cells."
        )
        donors = tuple(dict.fromkeys(row["donor_id"] for row in result["observations"]))
        headings = (
            f"{design['reference']} observed mean ({unit})",
            f"{design['candidate']} observed mean ({unit})",
            f"Observed difference, candidate - reference ({unit})",
        )
        keys = ("reference_mean", "candidate_mean", "difference")
        dose = observed["concentration"]
        tables.append(
            PrismTable(
                f"Observed pairs at {dose} {design['concentration_unit']} [{observed['status']}]",
                None,
                (),
                donors,
                tuple(
                    _one(label, (paired.get(donor, {}).get(key) for donor in donors))
                    for label, key in zip(headings, keys)
                ),
            )
        )
    return tables


def tables_from_run(run) -> list[PrismTable]:
    """Export the measured wells and saved reportable outputs of a verified donor_curve run."""
    from .workflow import verify_run

    run = Path(run)
    manifest = verify_run(run, expected_type="donor_curve")
    hashes = manifest["scientific_artifacts_sha256"]

    def snapshot(name):
        data = (run / name).read_bytes()
        if hashlib.sha256(data).hexdigest() != hashes[name]:
            raise ValueError(f"Scientific artifact changed: {name}")
        return data

    config = json.loads(snapshot("config.resolved.json"))
    result = json.loads(snapshot("results.json"), parse_float=Decimal)
    with io.StringIO(snapshot("input.csv").decode("utf-8-sig"), newline="") as stream:
        _, rows = _csv_rows(stream)
    design = config["design"]
    notes = [
        f"AgenticPrism {manifest['package_version']} / donor_curve",
        f"Run created (UTC): {manifest['created_utc']}",
        f"Source: {config['source']}",
        *[f"{key}: {value}" for key, value in design.items()],
        "Source well index row titles contain [donor_id, day, plate_id, well_id, drug] in input.csv order. "
        "Table row and replicate subcolumn numbers start at 1.",
        "Conditional fitted responses are saved predictions from the donor model (results.json / curve_grid).",
        *[
            f"{name} SHA-256: {hashes[name]}"
            for name in (
                "input.csv",
                "config.resolved.json",
                "results.json",
                "interpretation_facts.json",
            )
        ],
    ]
    tables = _observed_tables(rows, design) + _prediction_tables(result, design)
    tables.extend(_result_tables(result, design, notes))
    notes.extend(
        dict.fromkeys(
            result["must_mention"] + result["failing_items"] + result["limitations"]
        )
    )
    tables.append(
        PrismTable(
            "Run notes and provenance",
            None,
            (),
            tuple(notes),
            (_one("Note number", range(1, len(notes) + 1)),),
        )
    )
    return tables
