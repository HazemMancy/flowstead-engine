# IAPWS-IF97 (task M4-6, D125)

- `IF97-Rev.pdf`: IAPWS R7-97(2012), Revised Release on the IAPWS Industrial Formulation 1997 for the
  Thermodynamic Properties of Water and Steam (49 pages). Downloaded 2026-11-18 from
  https://iapws.org/technical-guidance/release/IF97-Rev.download (page https://iapws.org/technical-guidance/release/IF97-Rev).
  SHA-256 `c92f887e989cbf074af1fa982083dc54195d57691eab4fbc950ef6098d4cf1f4`, 406,950 bytes.
- Terms, from the release's cover: "Publication in whole or in part is allowed in all countries provided that
  attribution is given to the International Association for the Properties of Water and Steam". Licence class A
  (DATA_SOURCES). Attribution: International Association for the Properties of Water and Steam (IAPWS).
- `if97-tables.csv`: the coefficient tables built (Tables 1, 2, 6, 8, 10 and its footnote a, 11, 16, 19, 20, 21, 22,
  25, 26, 27, 34; columns table, i, I, J, n), parsed from the PDF's text by
  `validation/reference/if97_tables.py extract` (PyMuPDF). Nothing typed by hand. The engine's
  `crates/thermo/src/if97/coeffs.rs` is generated from it by `if97_tables.py rust`.
- Checked by the release's own verification tables: `crates/thermo/tests/if97.rs` and V050.
