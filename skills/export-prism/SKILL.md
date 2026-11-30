---
name: export-prism
description: Export editable GraphPad Prism data tables from a verified AgenticPrism donor-curve run or selected numeric CSV columns. Writes .pzfx directly and can request a native .prism save through a licensed local GraphPad Prism desktop installation.
---

# Export an editable GraphPad project

Use the [collection runtime](../agentic-prism/references/runtime.md). Choose a new output path outside the source run. The suffix selects the format, including mixed-case spellings.

```sh
agentic-prism export-prism --run runs/donor-001 --output donor-curves.prism
agentic-prism export-prism --run runs/donor-001 --output donor-curves.pzfx
agentic-prism export-prism --csv assay.csv --title "Binding" --x "Concentration (nM)" --y Candidate --y Reference --row-titles Sample --output binding.pzfx
```

**Native .prism.** The command asks a licensed local GraphPad Prism 10 or later on macOS or Windows to open a staged PZFX and save it in native format. Use `--prism-app` for a nonstandard application path. Success requires a native archive and a successful data-sheet comparison. The desktop save still requires acceptance on a licensed installation. If the installed version cannot perform the scripted save, export a PZFX and use **Save As** in Prism to select the native format. Check that copy against the original input with the same source options.

```sh
agentic-prism verify-prism-export --input donor-curves.prism --run runs/donor-001
```

**Portable .pzfx.** A plain project contains editable numeric data sheets. To keep an existing graph or layout, open the exported PZFX in Prism, customize it and save a PZFX copy. Pass that copy back with `--template styled.pzfx` for data with the same sheet titles, X/Y headers, series order and replicate counts. The supported template profile includes plain numeric XY and Column sheets. Prism handles its saved graph and analysis settings when opened. Template Info fields and opaque project content travel with the file. Choose a template intended for the recipient. The exporter rejects visible scripts, unsupported table structures and excluded cells. Read-back covers the exported data sheets.

**Saved runs.** Automatic mapping supports `donor_curve`. Each donor has an XY table of measured wells, with separate replicate subcolumns. The source well index maps those subcolumns back to the donor, day, plate, well and drug. Saved conditional curves have their own sheets when the original fit is reportable. The project also carries endpoint estimates, reporting status, measured pairs when available, units and source hashes. A withheld endpoint stays blank with its status and reasons. Saved predictions and intervals are static values. Changing wells in Prism does not rerun the AgenticPrism donor model.

**Other data.** Map an explicitly selected UTF-8 CSV to one sheet. Give a numeric X for XY or omit X for Column. Repeat `--y` in the desired order. Empty numeric fields remain empty. Preserve identifiers with `--row-titles`. Numeric columns require finite numeric values; censored strings need a prior decision on representation. For another analysis type, select its appropriate saved CSV and columns. [File-level verification and limits](../../validation/PRISM_EXPORT_2026-11-30.md)
