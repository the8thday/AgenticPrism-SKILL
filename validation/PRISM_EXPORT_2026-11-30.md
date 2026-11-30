# Editable GraphPad export — 2026-11-30

Editable project export in AgenticPrism 0.17.0. The input is either a verified `donor_curve` run or explicitly mapped columns in a UTF-8 CSV. The package version and analysis methods remain at 0.17.0. [Export instructions](../skills/export-prism/SKILL.md)

## Portable PZFX

The [synthetic donor example](../fixtures/prism_export/multi-donor-curves.pzfx) generated 28 editable data sheets. The file SHA-256 was `5fc77d5255577db4cc3139d39542b57ed3c1b03e5652d83f3d995c2df2f348ef`. A fresh analysis carries its own run timestamp and provenance.

| Compared to the saved source | Result |
|---|---|
| 12 measured donor sheets and the well index | All 432 well values, identifiers, concentrations and replicate positions matched |
| 12 conditional fitted sheets | All 2,472 saved responses at their saved concentrations matched |
| Prespecified 1 nM comparison | All 12 donor identifiers, arm means and paired differences matched |
| Five endpoint rows | Reportability status, available estimates and interval endpoints matched |
| Provenance sheet | Required interpretation notes and the four recorded SHA-256 source hashes matched |

The CLI read-back checks XML cell text, labels, replicate positions and empty cells. For an external check, R `pzfx` 0.3.1 read all 28 sheets. That package normalizes commas in text labels, so the independent R check also used `xml2` for exact well identifiers and notes. The file passed `xmllint` validation against GraphPad's Mac Prism 6, 7 and 8 XSDs. [R check](prism_export/validate_prism_export.R) · [R reader source](https://github.com/Yue-Jiang/pzfx/tree/ceb5dbb5331d702d0197b26f773816c339dbe835) · [Official schema archive](https://cdn.graphpad.com/faq/1638/file/schemasstylesheets.zip)

Template tests repopulated the data areas of a pinned GraphPad PZFX project. Info metadata, table references, rich column titles and the opaque Template payload survived the update. A separate R check read back the six Y replicate subcolumns. Recalculation or visual rendering of linked graphs in the desktop application remains unverified. GraphPad describes its PZFX template workflow and desktop recalculation in its integration guide. [Public test template](../fixtures/prism_import/pzfx/x_y_rep.pzfx) · [GraphPad integration guide](https://www.graphpad.com/support/faq/prism-integrated-saves-prism-files-instruments/)

## Native .prism

The adapter requests that local GraphPad Prism open a staged PZFX and save a new native archive. The original run, template and destination stay outside the Prism script. Before delivering a project, the CLI checks the native signature, sheet types and labels, subcolumn and row positions, missingness, explicit cell flags and numerical values. Native decimal reserialization may differ by up to `5e-15 × abs(source value)`. Text and zeros must match exactly in value. New files are published only after the comparison succeeds.

A public Prism 10.4.1 XY table supplied a native cross-check with six rows, two series of three replicates and three missing observations. A separately sourced Prism 11 Column project (native format `1-6-1`) passed the verifier with both group names and all 12 expected numbers. Its SHA-256 was `0d75e098d5780a6191f1822415ef7b6e1eb15109e8d05a452adc827301c1edb2`. These files were created elsewhere. [Paired native and XML fixtures](../fixtures/prism_import/prism2R) · [Prism 11 reference project](https://github.com/jdotc1/prism-native-mcp/blob/ef541c77a9ad8472c74bc756bb2de0ab28959049/src/prism_mcp/templates/column_violin_summary.prism)

No licensed Prism desktop was present on the validation host. A request for native output returned an actionable error and left the destination absent. Automated adapter tests cover staged files, completion, error and timeout paths. **PZFX-to-native saving, reopening the resulting archive in Prism, graph appearance and Windows desktop execution still require real-application acceptance.** GraphPad documents the native format beginning in Prism 10. Its script guide explicitly lists the older extensions for the Save command, so scripted native saving is version dependent. Manual Save As and a source comparison are available when a desktop build does not support that script. [Native format](https://www.graphpad.com/guides/prism/latest/user-guide/prism_file_format.htm) · [Script Save command](https://www.graphpad.com/guides/prism/latest/user-guide/opening_and_saving_prism_files.htm) · [Desktop file formats](https://www.graphpad.com/guides/prism/latest/user-guide/compatibility_between_prism_versions.htm)

## Reproduce

```sh
.venv/bin/agentic-prism analyze --config fixtures/donor_curve/config.json --output /tmp/prism-donor-run
.venv/bin/agentic-prism export-prism --run /tmp/prism-donor-run --output /tmp/prism-donor.pzfx
Rscript validation/prism_export/validate_prism_export.R /tmp/prism-donor-run /tmp/prism-donor.pzfx

# On a machine with licensed GraphPad Prism 10 or later
.venv/bin/agentic-prism export-prism --run /tmp/prism-donor-run --output /tmp/prism-donor.prism
.venv/bin/agentic-prism verify-prism-export --run /tmp/prism-donor-run --input /tmp/prism-donor.prism
```

A fresh run of the released donor fixture produced seven byte-identical scientific artifacts compared with the saved 0.17.0 example, including results, predictions, source input and interpretation facts. The original example also passed its manifest verification after export.

The final focused importer/exporter run passed 91 tests and skipped the licensed-desktop test. It includes real-file read-back, template matching, missing cells and withheld endpoints, destination preservation, independent-process lock contention and recovery after an interrupted desktop save. All three changed Skill directories passed the Skill validator. The new Python modules and tests passed Ruff.

The full regression run collected during development passed 1,208 tests in 556.17 seconds with eight existing Pandas warnings in the ADA module. After all export tests were added, pytest collected 1,243 tests. The final focused run above includes all 50 new export tests and 42 importer tests.

The public 0.17.0 package was built from a clean git archive. All 157 runtime files matched the source archive, wheel and isolated installation byte for byte. The installed CLI analyzed the synthetic donor fixture, verified seven scientific artifact hashes, exported and read back all 28 data sheets, rechecked the published example, and exported a CSV with a missing value. [Build and artifact hashes](prism_export/archive_build.json) · [Isolated installation results](prism_export/clean_install.json)
