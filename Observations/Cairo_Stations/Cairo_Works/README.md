# Cairo Montenotte · Annual NOₓ inventories

**The two records for 2023 disagree by 343.570 tonnes.** Italiana Coke reports 450.51 tonnes in its measurements-and-estimates column. A mirrored European facility register gives 106.940 tonnes. The equivalent gap in 2024 is just 6 kg. The cause of the 2023 difference remains unresolved.

## What the sources report

Annual nitrogen oxide masses in tonnes. The last column is a separate waste-to-energy reference for the two years selected for comparison.

| Year | Cairo · factor calculation | Cairo · measurements and estimates | Cairo · E-PRTR mirror | Modena · ARPAE, as NO₂ |
|---|---:|---:|---:|---:|
| 2021 | 421 | 172.8 | 233.400 | — |
| 2022 | 425 | 179.07 | 196.335 | 59.275 |
| 2023 | 411.31 | 450.51 | 106.940 | 62.404 |
| 2024 | 401.51 | 240.62 | 240.614 | — |
| 2025 | 360.45 | 137.02 | — | — |

A dash means outside the selected coverage. Precision follows the sources and the kg-to-tonne conversion. It says nothing about measurement uncertainty.

**For both 2022 and 2023 the reported Modena stack mass is numerically below each of the three Cairo figures.** The comparison stops there. The Cairo table has a process label, the European register uses a facility boundary, and ARPAE reports actual stack flows in Modena. The Cairo table alone does not establish a common NO₂ mass convention. The table cannot quantify a plant substitution in Val Bormida, an annual source term for a proposed plant or a change at an air-quality station.

## Reconstructing the Cairo figures

The [Province of Savona](https://www.provincia.savona.it/impianti/impianto-autorizzato-aia/italiana-coke-srl) hosts the operator’s annual monitoring reports. The operator labels one calculation AP-42. Multiplying the tonnes of coal charged by the stated factor of 0.82 kg NOₓ per tonne of coal and dividing by 1,000 reproduces all five entries to the printed precision. The last percentage in the original table is the ratio of the mixed column to the factor column. For 2023, 450.51 divided by 411.31 rounds to 110%. That figure is neither an error statistic nor a measurement of model accuracy.

| Report | Method note | NOₓ table | Coal feed | Reading of the table |
|---|---|---|---|---|
| 2021 | [p. 11](https://www.provincia.savona.it/sites/default/files/allegati/ippc/documenti-autocontrolli/ITALIANA%20COKE_Relazione%20Autocontrolli_2021.pdf#page=11) | [p. 12](https://www.provincia.savona.it/sites/default/files/allegati/ippc/documenti-autocontrolli/ITALIANA%20COKE_Relazione%20Autocontrolli_2021.pdf#page=12) | [p. 13](https://www.provincia.savona.it/sites/default/files/allegati/ippc/documenti-autocontrolli/ITALIANA%20COKE_Relazione%20Autocontrolli_2021.pdf#page=13) | Embedded image, visually transcribed |
| 2022 | [p. 11](https://www.provincia.savona.it/sites/default/files/allegati/ippc/documenti-autocontrolli/report-2022-italianacoke.pdf#page=11) | [p. 12](https://www.provincia.savona.it/sites/default/files/allegati/ippc/documenti-autocontrolli/report-2022-italianacoke.pdf#page=12) | [p. 13](https://www.provincia.savona.it/sites/default/files/allegati/ippc/documenti-autocontrolli/report-2022-italianacoke.pdf#page=13) | The process column is cropped, so the phase remains unassigned |
| 2023 | [p. 11](https://www.provincia.savona.it/sites/default/files/allegati/ippc/documenti-autocontrolli/report-italianacoke-2023.pdf#page=11) | [p. 12](https://www.provincia.savona.it/sites/default/files/allegati/ippc/documenti-autocontrolli/report-italianacoke-2023.pdf#page=12) | [p. 13](https://www.provincia.savona.it/sites/default/files/allegati/ippc/documenti-autocontrolli/report-italianacoke-2023.pdf#page=13) | Combustion flue gases |
| 2024 | [p. 14](https://www.provincia.savona.it/sites/default/files/allegati/ippc/documenti-autocontrolli/report-autocontrolli-2024.pdf#page=14) | [p. 15](https://www.provincia.savona.it/sites/default/files/allegati/ippc/documenti-autocontrolli/report-autocontrolli-2024.pdf#page=15) | [p. 17](https://www.provincia.savona.it/sites/default/files/allegati/ippc/documenti-autocontrolli/report-autocontrolli-2024.pdf#page=17) | Embedded image, visually transcribed |
| 2025 | [p. 15](https://www.provincia.savona.it/sites/default/files/allegati/ippc/documenti-autocontrolli/itcoke_report2025.pdf#page=15) | [p. 16](https://www.provincia.savona.it/sites/default/files/allegati/ippc/documenti-autocontrolli/itcoke_report2025.pdf#page=16) | [p. 17](https://www.provincia.savona.it/sites/default/files/allegati/ippc/documenti-autocontrolli/itcoke_report2025.pdf#page=17) | Combustion flue gases marked (1), with no corresponding note visible on this page |

Each method note calls for a site-specific estimation protocol. The mixed column combines measurements and estimates for environmental reporting. Its label does not specify their relative contributions. The [2023 report, p. 7](https://www.provincia.savona.it/sites/default/files/allegati/ippc/documenti-autocontrolli/report-italianacoke-2023.pdf#page=7) dates the start of continuous monitoring at E2–E5 to 1 March 2023. [Page 52](https://www.provincia.savona.it/sites/default/files/allegati/ippc/documenti-autocontrolli/report-italianacoke-2023.pdf#page=52) refers to daily records sent weekly. The timing alone cannot explain the difference. A reconciliation needs the underlying E2–E5 totals, coverage and missing-hour treatment, the source list and unit convention behind the mixed column, and the corresponding facility declaration and revision history.

## Checking the European register

The [EEA catalogue](https://www.eea.europa.eu/en/datahub/datahubitem-view/9405f714-8015-4b5b-a63c-280b82861b3d) lists v16 of the industrial emissions data, published on 20 February 2026 and covering 2007–2024. The numerical check uses a [version-pinned third-party copy](https://huggingface.co/datasets/cassini-team-todo/eea-industrial-emissions/tree/b207268849951e756d4f39569982e7f943a05aba/tabular) of the v16 tables. The CSV publication field reads 13 February 2026. Hashes identify the bytes tested. A publisher-side checksum for these files remains unverified.

- The EEA [units, p. 8](https://huggingface.co/datasets/cassini-team-todo/eea-industrial-emissions/resolve/b207268849951e756d4f39569982e7f943a05aba/tabular/EEA_Industrial_Reporting_Metadata_v16.pdf#page=8), [quantity field, p. 22](https://huggingface.co/datasets/cassini-team-todo/eea-industrial-emissions/resolve/b207268849951e756d4f39569982e7f943a05aba/tabular/EEA_Industrial_Reporting_Metadata_v16.pdf#page=22) and [table definitions, p. 36](https://huggingface.co/datasets/cassini-team-todo/eea-industrial-emissions/resolve/b207268849951e756d4f39569982e7f943a05aba/tabular/EEA_Industrial_Reporting_Metadata_v16.pdf#page=36) distinguish kg per year in the air-release tables from other reporting units.
- F1_4 identifies Italiana Coke by `IT.CAED/170142003.FACILITY`. For all four years its reported NOₓ equals the Italy total for **main activity** 1(d) in F1_3. This checks internal consistency within one reporting chain.
- The [EEA site map](https://air.discomap.eea.europa.eu/arcgis/rest/services/Air/IED_SiteMap/MapServer/0/query?geometry=8.20,44.36,8.35,44.45&geometryType=esriGeometryEnvelope&inSR=4326&spatialRel=esriSpatialRelIntersects&outFields=*&returnGeometry=false&f=json) identifies `IT.CAED/170142003.SITE` with one facility, one installation and activities 1(d) and 1(c) in 2021–2024. The map verifies site identity and activities. It supplies no mass for this check.
- [Article 5 and Annex II, row 8](https://eur-lex.europa.eu/eli/reg/2006/166/oj/eng) specify the facility reporting scope and the annual air-release reporting threshold of 100,000 kg for NOₓ/NO₂. In the checked tables, Modena `IT.CAED/411222010.FACILITY` has CO₂ records but no NOₓ row for 2021–2024. The two ARPAE totals below that threshold are consistent with that absence. Missing entries remain null.

## Modena reference

[ARPAE](https://www.arpae.it/it/il-territorio/modena/report-a-modena/rifiuti/inceneritore-di-via-cavazza-monitoraggio-ambientale-report-vari) reports the following quantities at the existing via Cavazza plant. The annual series overlap for nine years and agree throughout for waste and NOₓ. The check separately reads the actual totals in each report, excluding the allowable quantities.

| Year | Waste incinerated (t) | NOₓ as NO₂ (kg) | ARPAE sources |
|---|---:|---:|---|
| 2022 | 205,046 | 59,275 | [Convention, p. 9](https://www.arpae.it/it/il-territorio/modena/report-a-modena/rifiuti/inceneritore-di-via-cavazza-monitoraggio-ambientale-report-vari/inceneritore-modena-sintesi-dati-di-funzionamento-e-attivita-di-controllo-2022-2.pdf#page=9) · [Annual series, p. 11](https://www.arpae.it/it/il-territorio/modena/report-a-modena/rifiuti/inceneritore-di-via-cavazza-monitoraggio-ambientale-report-vari/inceneritore-modena-sintesi-dati-di-funzionamento-e-attivita-di-controllo-2022-2.pdf#page=11) · [Actual totals, p. 12](https://www.arpae.it/it/il-territorio/modena/report-a-modena/rifiuti/inceneritore-di-via-cavazza-monitoraggio-ambientale-report-vari/inceneritore-modena-sintesi-dati-di-funzionamento-e-attivita-di-controllo-2022-2.pdf#page=12) |
| 2023 | 215,927 | 62,404 | [Convention, p. 9](https://www.arpae.it/it/il-territorio/modena/report-a-modena/rifiuti/inceneritore-di-via-cavazza-monitoraggio-ambientale-report-vari/sintesidatifunzionamentoecontrolloinceneritore2023#page=9) · [Annual series, p. 11](https://www.arpae.it/it/il-territorio/modena/report-a-modena/rifiuti/inceneritore-di-via-cavazza-monitoraggio-ambientale-report-vari/sintesidatifunzionamentoecontrolloinceneritore2023#page=11) · [Actual totals, p. 12](https://www.arpae.it/it/il-territorio/modena/report-a-modena/rifiuti/inceneritore-di-via-cavazza-monitoraggio-ambientale-report-vari/sintesidatifunzionamentoecontrolloinceneritore2023#page=12) |

## Reproduction

From this directory, Python 3.11 or later can check the [reviewed inputs](data/inputs.json) and [derived results](data/comparison.json) offline with the standard library.

```sh
python3 -B scripts/compare.py
python3 -B scripts/check.py
```

To audit the originals, choose an external cache and install Poppler’s `pdftotext` and `pdfimages`. Only `--fetch` uses the network and requires curl. It retrieves missing files and never overwrites an existing source.

```sh
CACHE="${XDG_CACHE_HOME:-$HOME/.cache}/cairo-annual-air-v16"
python3 -B scripts/verify_sources.py --cache "$CACHE" --fetch
python3 -B scripts/verify_sources.py --cache "$CACHE"
```

[Source metadata](data/sources.json) records URLs, page numbers, sizes and checksums. A fresh audit transfers about 94 MB and retains about 21 MB outside this directory. The 72.65 MB F1_4 file is hashed as a stream. Only the header and the two facility IDs are retained, with a second hash for the 14.5 kB subset. An offline recheck verifies that subset. The live EEA map is checked by fields if the response bytes change.

Two tables are images. The verifier checks the RGB pixel hashes of the embedded rasters and uses the reviewed figures in `VISUAL`. For independent inspection the listed bounds are left, top, right and bottom pixel offsets from the upper left. The hashes verify image identity. A reader must still assess the transcription. The other tables are extracted from PDF text.

For a deliberate rebuild, use `--write` on the offline source audit to regenerate `data/inputs.json`, then on `scripts/compare.py` to regenerate `data/comparison.json`. Review the changes and rerun the tests. Keep original reports and raw register files outside the repository.
