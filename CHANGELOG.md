# Changelog

All notable changes to this project will be documented in this file.

## [Unreleased]

### Changed

- The development dependency `ty` now requires 0.0.107 or newer, up from 0.0.83. Older ty does
  not know the `missing-attribute` rule the source suppresses, so it reported 2 diagnostics on a
  clean tree. Development only; users installing the package see no difference.

## [1.4.1] (2026-11-16)

### Fixed

- A repeated `\Key=` whose earlier value is not a list of items no longer raises. 1.4.0 merged the
  occurrences whenever the earlier one merely ended with an unescaped `)`, so free text with a
  parenthetical was glued onto the following list: `\Note=see (ref) \Note=(two)` and
  `\ModResUnimod=see (ref) \ModResUnimod=(2|UNIMOD:1|Acetyl)` both raised a `PeffParseError` on the
  merged value, where 1.3.0 read the last value. The occurrences are merged only when the earlier
  value is a list of items, which is tested by tokenising it; anything else keeps the last value and
  warns naming the value it drops, as every other repeated key does. A repeated key that really is a
  list of items still keeps the items of every occurrence, in file order.
- `apply_variants()` now treats a variant as applied when it **equals** one of the entry's
  annotations, not when it is the same object. Passing `VariantSimple(2, "C")` rather than the
  instance from `entry.variant_simple` applied the substitution and still listed the variant as
  pending on the derived entry, so the form claimed a variant its sequence already contained. The
  models are frozen values, so an equal variant is the same variant; one occurrence is consumed per
  application, and an entry that lists the same variant twice still keeps the second as pending.
- `apply_variants()` no longer accepts a variant downstream of a `*` stop. A nonsense variant ends
  the protein (§3.3.8), so the later positions do not exist in that form: applying
  `(5|*)` and `(8|Q)` together truncated the sequence at 5, never applied the `Q`, and still listed
  both in `VariantForm.applied`, with no warning. It now raises `PeffError` naming both variants, so
  everything `applied` lists is in the sequence. `variant_forms()` reports such a combination as
  skipped and carries on, as it already did for overlapping variants, and a stop that is the last
  variant of a form still applies every one of them.
- `apply_variants()` now validates a `\VariantComplex` replacement the way it validates a
  `\VariantSimple` substitution. `(4|5|Q*)`, `(4|5| Q )` and `(4|5|q1)` were spliced into the
  sequence verbatim, so a form could hold an asterisk, a space or a digit where a residue belongs,
  and a `Q*` produced no truncation. The replacement must now be amino acid letters, or empty for
  the deletion §3.3.9 writes as `(100|100|)`. The asterisk is refused rather than treated as a
  stop: §3.3.9 gives it no meaning, and the nonsense codon is a `VariantSimple` (§3.3.8).

## [1.4.0] (2026-11-16)

### Added

- `SequenceEntry.apply_variants()` and `SequenceEntry.variant_forms()`, with the new
  `VariantForm` model: build the sequence a `\VariantSimple` or `\VariantComplex` describes
  (§3.3.8, §3.3.9) instead of only reading the annotation. `VariantForm.entry` is an ordinary
  `SequenceEntry`, so `to_proforma()`, `to_record()` and `write_peff()` work on it unchanged, and
  `position_map` says where every original residue went. Modifications, `\Processed`,
  `\Proteoform` and the un-applied variants are remapped onto the new coordinates; anything that
  cannot be remapped is dropped with a `PeffWarning` rather than left pointing at the wrong
  residue. `variant_forms()` yields the reference form and then one form per variant, with
  `max_combination=`, a `limit=` checked before any sequence is built, `proteoforms=True` for the
  combinations a file declares through annotation ids (§3.4.2), and `mandatory=True` for a
  `ProteoformDb=true` database (§3.4.1).

### Fixed

- The `to_records()` docstring no longer says its list of keys is in `RECORD_KEYS` order: the list is
  grouped by type, and the sentence now says so, as the README does.
- An unrecognised value in a header-declared `boolean` custom field is now reported with a
  `PeffWarning` and kept as the raw string, like every other field type, instead of being
  silently read as `False`. `true`, `1`, `yes`, `false`, `0` and `no` are still recognised,
  case-insensitively, and coerce to the matching `bool`.
- A repeated `\Key=` on a description line no longer drops data. The spec forbids
  repeating a key (§3.3.3), but files do it, including the PSI's own `PEFF_Tiny_Valid`
  example, where `\ModResUnimod` appears twice and pefftacular kept only the second site,
  silently, on read and on write. A repeated key whose value is a list of items - an
  annotation key or a header-declared custom key - now keeps the items of every
  occurrence, in file order; any other repeated key keeps the last value as before and
  warns with a `PeffWarning` naming the value it drops.
- The annotation validation pass now checks `\Proteoform` sequence ranges against the
  entry's sequence bounds, warns on reversed sequence ranges (`start > end`) across
  `VariantComplex`, `Processed`, and `Proteoform`, and warns on dangling annotation ID
  references in `DisulfideBond` and `Proteoform`. Data parsing remains permissive while
  emitting `PeffWarning` naming the entry and the offending values.
- `write_peff()` no longer doubles the backslashes in a quoted `CustomKeyDef` value, so a
  header that declares a `RegExp` is written the way the spec writes it (§3.3.2 gives
  `RegExp="([0-9]+)\|([0-9]+)\|..."`, one backslash before each pipe). Reading the spec's
  own example and writing it back produced `RegExp="([0-9]+)\\|..."`, which another reader
  taking the quoted value literally compiles as an alternation around a literal backslash
  instead of a pipe. pefftacular's own reader undid its own doubling, so the models
  round-tripped and only the text was wrong. A file written by 1.3.0 or earlier still reads
  back to the same regex and is now rewritten in the spec's form. A value the literal form
  cannot hold, one with two consecutive backslashes or ending in one, still has every
  backslash escaped, since that is what reads back.
- `write_peff()` now reports, with a `PeffWarning`, what its own reader would complain about
  on the file it just wrote, plus one thing the reader never reports. It warns when the
  entries written under a prefix disagree with that database's `NumberOfEntries` (the reader's
  wording), when an entry's prefix matches no database block, when an entry's `Length` differs
  from its sequence (the reader's wording again, naming the entry the same way), and when a
  `prefix:DbUniqueId` is written twice. The warnings are collected while the entries are
  formatted and raised before anything reaches the destination, so a file is still written
  unless the caller turns the warning into an error. A header with no `NumberOfEntries`, or
  with no database blocks at all, makes no claim about the entries and gets no warning. Each
  kind is one warning however many entries it covers: a single occurrence reads exactly like
  the reader's sentence about it, and more than one is counted with the first three named, so
  a file where every entry is wrong costs one message rather than one per entry. Remembering
  the identifiers costs one set of `(prefix, id)` pairs.

### Documentation

- Add a tables guide with the record-export API reference and executable pandas/polars examples.

## [1.3.0] (2026-11-14)

### Added

- `from_records()`, the inverse of `to_records()`: it turns flat records (a data frame's
  rows) back into `SequenceEntry` objects for `write_peff()`. Each record must carry every
  key in `RECORD_KEYS`, and a missing key, an unknown key, a key set twice, a bad value or
  a value that would not read back as itself raises `PeffWriteError` with the record's
  `index`, because a dropped column is how a caller loses data without noticing. `None`,
  float `NaN` and the pandas/polars missing markers mean the entry has no value for that
  key, while `""` is an empty value and is kept, since a PEFF file can hold one. The
  optional second argument is the file header, read only for its `CustomKeyDef`
  declarations: without it a record's `custom_values` raises instead of being read back as
  unknown keys, so those values cannot be silently dropped.

## [1.2.2] (2026-11-06)

### Fixed

- A FASTA header that repeats a key no longer reports two values for it. `SequenceEntry.from_fasta()` kept the first value in the typed field and the last in `extra`, so `sp|P1 GN=a GN=b` gave `gname="a"` with `extra["GN"]="b"`, `to_fasta()` wrote `GN` twice, and reading that header back could keep the other value. A repeated key now keeps its first value and the later occurrences are dropped, matching the typed fields and fastatacular, and `to_fasta()` writes a key held by both a typed field and `extra` once, from the typed field.

## [1.2.1] (2026-10-26)

### Fixed

- An entry line with leading whitespace (`  >sp:B ...`) starts a new entry instead of being appended to the previous entry's sequence. Leading whitespace is now ignored before checking for `>`, `#` and `;` on every line, as fastatacular does, in `read_peff()`, `PeffReader`, streams and compressed input. Indented `# ` file header lines (including `# PEFF 1.0`) are read as header lines instead of raising `PeffParseError`. Sequence lines still lose all whitespace.

## [1.2.0] (2026-10-08)

### Added

- `compression` argument on `read_peff()`, `PeffReader`, `to_records()` and `write_peff()`, typed by the new exported alias `Compression = Literal["infer", "gzip", "bz2", "xz"] | None` (the same argument as fastatacular, after pandas). `"infer"` (the default) keeps today's behaviour: readers detect gzip, bzip2 or xz from the magic bytes, the writer compresses by the `.gz`/`.bz2`/`.xz` suffix (any case), and open handles are plain. An explicit format overrides the suffix or content (a reader raises `PeffParseError` if the bytes are not in that format) and works on binary handles, which are left open; with a text handle it raises `PeffError` with an "open in binary mode" hint. `None` is always plain text. Readers and `write_peff()` also accept binary handles for plain text. An unknown value raises `PeffError` listing the valid ones.

### Fixed

- `SpecificKey` / `SpecificValue` database header lines (spec section 3.3.1) are no longer dropped: they are read into `DatabaseHeader.specific_keys` as `SpecificKeyDef(key_name, description, value)` objects and written back, so they survive a `read_peff()` / `write_peff()` round trip.
- `SequenceEntry.from_fasta()` takes the accession of an NCBI `gi|<number>|<db>|<accession>|` header from the 4th field, with the database (`ref`, `gb`, `emb`, `dbj`, `pdb`, `sp`, `tr`...) as the prefix: `gi|4557757|ref|NP_000240.1|` gives `ref` / `NP_000240.1`, not `gi` / `4557757`. UniProt `sp|`/`tr|` headers are unchanged.
- `SequenceEntry.to_proforma()` raises `PeffError` (`None` with `errors="skip"`) for a sequence holding a residue ProForma 2.0 cannot express, such as the PEFF interruption `*` or gap `-`, instead of returning an invalid ProForma string. A `*` removed by a stop `VariantSimple` truncation is still fine. A `VariantSimple` substitution outside `A`-`Z` (lowercase, non-ASCII) raises an error naming the variant.
- `SequenceEntry.to_proforma()` raises `PeffError` (`None` with `errors="skip"`) for a modification accession or name containing `|` or `#`, as it already did for a square bracket. ProForma 2.0 has no escape for them, so the string meant another modification: `[M:a|b]` reads as two alternative tags and `[M:a#b]` as `a` in ambiguity group `b`.
- `SequenceEntry.to_proforma()` writes a modification once per site when `\ModResPsi`/`\ModResUnimod` and `\ModRes` list it in different case or spacing (`MOD:00046` and ` mod:00046`), instead of twice, which a ProForma reader counted as two modifications (double the mass shift). Accessions are compared ignoring case; the CV prefix is written in upper case.
- `SequenceEntry.to_proforma()` also writes a modification once per site when the same PSI-MOD or Unimod id is spelled with different zero-padding or a space after the colon (`MOD:00046` and `MOD:46`, `MOD:00046` and `MOD: 00046`, `UNIMOD:21` and `UNIMOD:021`), instead of twice (double the mass shift in a ProForma reader). Numeric accessions are compared as numbers and written in canonical form: PSI-MOD zero-padded to 5 digits (`MOD:00046`), Unimod unpadded (`UNIMOD:21`); a lone `MOD:46` is now written `MOD:00046`. Different CVs, and name tags (`[M:name]`) versus accessions, are never merged.
- `write_peff()` compresses a path ending in `.gz`, `.bz2` or `.xz` in that format, so `write_peff(..., "x.peff.gz")` round-trips through `read_peff()` instead of writing plain text under a `.gz` name.

### Changed

- `SequenceEntry.to_proforma()` now writes PSI-MOD and Unimod accessions in canonical form, whatever spelling the PEFF file used: `MOD:` ids are zero-padded to 5 digits (`MOD:46` is written as `MOD:00046`) and `UNIMOD:` ids are unpadded (`UNIMOD:021` is written as `UNIMOD:21`), with the CV prefix in upper case. Code that compares `to_proforma()` output against the original accession text may need updating.
- The source distribution now contains only the source, tests and the README, changelog, citation and license files: no paper, docs, lockfile or repository tooling.

## [1.1.0] (2026-09-24)

### Added

- `to_records(source)`, `PeffReader.to_records()` and `SequenceEntry.to_record()`: one
  plain `dict` per entry with stable snake_case keys (`RECORD_KEYS`), annotations as their
  PEFF value text, ready for `pandas.DataFrame(records)` or `polars.DataFrame(records)`.
  No new dependency.
- `SequenceEntry.from_fasta(header, sequence, *, prefix=None)` and `entry.to_fasta()`
  convert to and from plain FASTA with UniProt-style headers (`sp|P12345|NAME_HUMAN ... OS=
  OX= GN= PE= SV=`). They take plain strings, so there is still no dependency on
  fastatacular.
- `entry.to_proforma(*, mods="psimod"|"unimod", variants=())` renders the sequence and its
  `\ModResPsi` / `\ModResUnimod` (and matching `\ModRes`) sites as a ProForma 2.0 string.
  Unknown (`?`) positions are handled, and `VariantSimple` substitutions can be applied.
  `errors="skip"` returns `None` for an entry that cannot be written (for example, a site
  past the end of the sequence) instead of raising `PeffError`.
- `read_peff()` and `PeffReader` read gzip, bzip2 and xz compressed files directly (`proteins.peff.gz`). The format is detected from the magic bytes. Paths are opened once, so pipes and FIFOs work, even when the first chunk written is shorter than the magic number; `bz2` and `lzma` are imported only when needed. Standard library only; no new dependency.
- `write_peff(..., verify=False)` skips the per-entry read-back check (about three quarters of the write time) for entries that came unchanged from `read_peff()`/`PeffReader` or were already written once. The default, `verify=True`, is unchanged; the basic checks (empty or malformed prefix, id or sequence, line breaks, duplicate keys) always run.

### Performance

- Description-line lexer fast paths: `split_description_keys`, `split_items` and the escaped `split_fields` skip the character-by-character scan when the text holds no backslash escape or nested parens. Output is identical (checked against the 1.0 implementation with Hypothesis and on the 20k-entry human UniProt PEFF). On that file (one core, indicative) `read_peff` takes about 2.2 s instead of 4.6 s, and `write_peff` 3.2 s instead of 5.6 s (0.9 s with `verify=False`).
- `write_peff()` consumes `entries` as a stream instead of building a list, and spools the formatted text to a temporary file past 32 MiB, so a large write no longer holds every entry's text in memory. The validate-before-write guarantee is unchanged: on a `PeffWriteError` a path is not created and nothing is written to a handle.

### Fixed

- A file that is not valid UTF-8, or a corrupt or truncated compressed file, raises `PeffParseError` ("Cannot read the input after line N", chained to the original error) instead of a bare `UnicodeDecodeError`.

## [1.0.0] (2026-09-23)

The public API (everything in `pefftacular.__all__`) is now stable and follows semantic versioning.

### Changed

- **Breaking:** `PeffReader` now follows the same contract as `fastatacular.FastaReader`: a path is opened in `__enter__`, not in `__init__` (constructing a reader no longer leaks an open file), and accessing `.header` or iterating outside a `with` block raises `RuntimeError`. Use `with PeffReader(path) as reader:` or `read_peff()`.
- `SequenceEntry` is now explicitly unhashable (`__hash__ = None`). It holds `custom_values` / `extra` dicts, so `hash()` already failed; it now fails with a clear `TypeError` at the class level. Equality is unchanged.
- `parse_position` in the internal `_parser` module is now `_parse_position`; the old name remains as an alias.
- `PeffWriteError` has an `.index` attribute (0-based position of the bad entry, `None` for header problems) and its message starts with `Entry N: ` for entry problems, matching `fastatacular.FastaWriteError`.
- `write_peff()` now serializes every entry before writing anything, so a custom-key value that no longer matches its RegExp also leaves the destination untouched (it used to fail after the header and earlier entries were written).
- Classifier is now `Development Status :: 5 - Production/Stable`.
- The wheel ships `py.typed`, so type checkers use the package's inline type hints.

### Fixed

- Entering `with` a second time on a path `PeffReader` (e.g. `with r: r.header` then `with r: list(r)`) no longer fails with "I/O operation on closed file": the reopened file is read from the top, like `fastatacular.FastaReader`. A stream reader still continues where it stopped.
- `write_peff()` now re-parses each description line and the header it writes and raises `PeffWriteError` (with `.index` for entries) if they would read back differently or not at all, instead of writing a corrupt file. Caught cases include a string position holding `|` or an unbalanced paren (`VariantSimple("1|2", "A")`, `VariantSimple("1)", "A")`), a `ModRes*` with no positions, an `id` / `db_unique_id_key` / `extra` value containing ` \Key=`, an `extra` key that is a known PEFF key or contains `=`, a non-integer `Proteoform.annot_id_refs`, a `peff_version` that is not `N.N`, and a `DatabaseHeader.extra` key that repeats a known header key or contains `=`. It also rejects a key present in both `custom_values` and `extra`, and a sequence that would start a wrapped line with `;` or `#`. `""` vs `None` for optional text and `"5"` vs `5` for positions are still accepted. The check costs about one extra parse per entry (the 20k-entry human UniProt PEFF writes in about 4.5 s). The whitespace and line-break pre-checks use a single regex scan and a line count, walking the entry only to name the offending field.
- Lines starting with `;` (FASTA comments) are skipped, as in `fastatacular`, instead of being glued into the sequence. A `#` line after an entry's `>` line is skipped with a `PeffWarning` instead of becoming part of the sequence.
- `DatabaseHeader`, `FileHeader` and `CustomKeyValue` are now explicitly unhashable (`__hash__ = None`), like `SequenceEntry`: they hold dicts, so `hash()` already failed, now with a clear `TypeError` at the class level.
- The sdist no longer ships the spec PDF, docs, or repo tooling (hatch `only-include`); the unused `MANIFEST.in` is removed.
- `scripts/release_version.py sync --set X.Y.Z` also sets `date-released` in `CITATION.cff`.
- Whitespace inside sequence lines (spaces, tabs) is now removed, not only at line ends. It used to be kept, so `write_peff()` rejected the parsed entry and a read -> write round trip failed.
- A `>` entry with no sequence now raises `PeffParseError` (the writer already rejected empty sequences, so such a file could be read but not written back).
- Non-blank text between the header and the first `>` entry line now raises `PeffParseError` instead of being dropped silently (spec section 3.3.1: header lines start with `# `).
- Files starting with a UTF-8 BOM are now read (paths are opened as `utf-8-sig`; a BOM at the start of a stream is skipped). They used to fail with "First line must be '# PEFF <version>'".
- `write_peff()` no longer ignores edits to a parsed custom-key value: `dataclasses.replace(value, fields=...)` used to write the stale original text from `CustomKeyValue.raw`. `raw` is now used verbatim only if re-parsing it with the key's `CustomKeyDef` gives the value's current `fields`, otherwise the item is rebuilt from `fields`. Unedited values still round-trip byte-exact.
- The last database block in the file header is no longer dropped when the header runs straight into the first `>` entry without a closing `# //` (now a `PeffWarning`), or when a `# //` separator has trailing whitespace. Previously its `Prefix` and `CustomKeyDef`s were lost and its custom keys ended up in `extra`.
- A blank line inside the file header no longer ends the header and discards the database blocks after it. It is skipped with a `PeffWarning` (spec section 3.3.1: every header line starts with `# `). Blank lines between the header and the first entry are still ignored silently.
- `write_peff()` now escapes a `Proteoform` id, so an id containing `|` or an unbalanced paren no longer writes an unparseable line.
- `write_peff()` no longer writes a trailing `|` for a `DisulfideBond` with `description=""` (it read back as `None`, so the text changed on a second write).
- A quoted `Description` or `RegExp` in a `CustomKeyDef` may now contain an unbalanced paren; it used to raise `PeffParseError` on read.
- `write_peff()` raises `PeffWriteError` instead of writing a corrupt file when an edited field of a `RegExp`-controlled custom key can no longer be read back through the RegExp, when any header or entry value contains a line break, when a prefix contains `:` or whitespace, when a `db_unique_id` contains whitespace, or when a sequence contains whitespace or `>`. The check runs before anything is written.
- The reader now warns (`PeffWarning`) on the spec's illegal examples it used to accept silently: a `VariantSimple` new residue that is not one letter or `*` (section 3.3.8), a `VariantComplex` new sequence with non-residue characters, or a single-residue substitution that should be a `VariantSimple` (3.3.9), and a `Processed` item without an accession or name (3.3.13).

### Tests

- `tests/test_spec_examples.py`: every example in the PEFF 1.0 specification (header, custom keys, entry rules, TYRO3, insulin, legal and illegal annotation examples) parses to the expected structure and writes back; fixtures in `tests/fixtures/spec/`.
- `tests/test_properties.py`: Hypothesis properties for write -> read -> write stability, edited custom-key fields, and malformed input raising only `PeffError`. `HYPOTHESIS_PROFILE=thorough` runs 5000 examples per property.

## [0.4.4] (2026-09-23)

### Fixed

- The description-line key scan now honours spec escapes (section 3.3.3): an escaped unbalanced paren (e.g. a `ModRes` named `odd ( name`, written as `odd \( name`) no longer swallows the following `\Key=`, so such entries round-trip.
- `write_peff()` now escapes the free-text fields `PName`, `GName`, `TaxName` and `Comment` (`\`, `|`, unbalanced parens) and the reader unescapes them, so values containing those characters or ` \Key=` round-trip.
- The deprecated `\Variant=` key now warns with `PeffWarning` instead of `DeprecationWarning`, like every other spec issue.
- `write_peff()` now escapes custom-key fields built from `fields` (keys without a `RegExp`), so a `|` or unbalanced paren in a field no longer reads back as an extra field or a parse error.
- `PeffParseError` raised while parsing an annotation value now carries the entry's line number (`.line`) instead of `None`.
- The `Proteoform` parse-error hint now shows `annotIdRefs` as optional, matching the parser (2 fields accepted).
- README: `ModResUnimod` / `ModResPsi` examples use `positions`, not `position`.
- `CITATION.cff`: `date-released` for 0.4.3 is 2026-09-23.

## [0.4.3] (2026-09-23)

### Changed

- First release archived on Zenodo; no code changes.

## [0.4.2] (2026-09-23)

### Fixed

- Zenodo archiving: removed the grant ids and hard-coded version from `.zenodo.json`, which made Zenodo reject the previous release. Funding is now credited in the README.

## [0.4.1] (2026-09-23)

* Publish from GitHub Actions with PyPI trusted publishing (`publish.yml`);
  release metadata is checked against the tag.
* Keep `__version__` and `CITATION.cff` in sync with
  `scripts/release_version.py` (`just set-version X.Y.Z`).
* CI tests Python 3.12-3.14 on Linux plus macOS and Windows, the lowest
  direct dependency versions, and the built wheel.
* Standardize citation and package metadata.

## [0.4.0] (2026-07-10)

### Breaking

* `DisulfideBond.positions` renamed to `DisulfideBond.annot_id_refs` to reflect that a `\DisulfideBond` references prior `ModResPsi` entries by annotation ID, not by residue position (spec section 3.4.2).

### Spec compliance

* Entry-item components now honor the spec's backslash escaping (section 3.3.3): `\|`, `\(`, `\)`, and `\\` parse as literals, and `write_peff()` emits those escapes so values containing pipes or unpaired parens round-trip. Balanced parens (e.g. `N-linked (GlcNAc...)`) are left unescaped.
* Database-level `# GeneralComment=` lines are now preserved on `DatabaseHeader.general_comments` and re-emitted, instead of being silently dropped.
* `DbName` is now included in the missing-mandatory-key warning for database headers.
* `ProteoformDb` and `HasAnnotationIdentifiers` header flags are now recognized case-insensitively (tolerating the spec's own `ProteoformDB` / singular-form variants).

### Errors, warnings, and logging

* Added a `PeffError` base class (subclass of `ValueError`); `PeffParseError` and `PeffWriteError` now derive from it, so any library failure can be caught with a single `except PeffError`.
* Parse/write errors now carry an actionable `hint`, and `PeffParseError` attaches its `context` and `hint` as exception notes (PEP 678) so they appear in tracebacks.
* Non-fatal spec violations are now emitted through a dedicated `PeffWarning` category (subclass of `UserWarning`), so they can be filtered or escalated on their own: annotation `MUST`-rule checks (positions outside `1..len(sequence)`, empty `VariantSimple` `newAminoAcid`, missing required accession/name on `ModRes*`) plus the existing version/header/count/custom-value warnings.
* Added `logging` throughout the reader and writer under the `pefftacular.parser` / `pefftacular.writer` loggers (with a package-level `NullHandler`), for a behavioral trace at `DEBUG`/`INFO`.

### Tooling & docs

* Added `AGENTS.md` and `CLAUDE.md` guidance for AI coding agents.
* Reworked the `justfile`: `just check` is a single read-only pre-commit gate (format-check + lint + types + tests over `src` and `tests`), and `just fix` auto-applies fixes.
* Documented error handling, spec-violation warnings, and logging in the README.

## [0.3.0] (2026-05-14)

* Header-declared custom keys (`# CustomKeyDef=`) now drive typed parsing of entry values: registered keys are parsed via their `RegExp` (with pipe-split as fallback) and coerced per `FieldTypes` (`integer`, `decimal`, `boolean`, `date`, `time`, `string`, `enumeration`).
* Parsed custom-key values are exposed on `SequenceEntry.custom_values`, with the raw string preserved alongside for lossless round-trip writing.
* Undeclared custom keys continue to land in `SequenceEntry.extra` unchanged.
* `CustomKeyDef` now captures the `ConceptCURIE` field.
* Multiple `# CustomKeyDef=` lines per database are preserved instead of silently overwriting each other.
* Field tokenization is now quote-aware so a `RegExp` value containing escaped pipes survives splitting.

## [0.2.0] (2026-03-18)

* Added `DisulfideBond`, `Proteoform`, `SequenceRange`, and `OptionalTagDef` models.
* `\DisulfideBond=` and `\Proteoform=` entry keys now parse into typed fields instead of `extra`.
* `\OX=` (UniProt NcbiTaxId alias) now maps to `ncbi_tax_id`.
* `\ID=`, `\DbUniqueId=`, and `\Comment=` entry keys now parse into named fields.
* `\Variant=` (deprecated since 2015) now emits a `DeprecationWarning`.
* `DatabaseHeader` gains named fields: `db_description`, `db_date`, `db_sources`, `decoy`, `conversion`, `has_annotation_identifiers`, `proteoform_db`, `optional_tag_defs`.
* `db_source: str | None` replaced by `db_sources: tuple[str, ...]` to support multiple `DbSource` lines.
* Multi-value header keys (`DbSource`, `OptionalTagDef`) no longer silently overwrite on repeated lines.
* `annot_id: int | None` field added to all annotation models (`VariantSimple`, `VariantComplex`, `ModResUnimod`, `ModResPsi`, `ModRes`, `Processed`) for `HasAnnotationIdentifiers=true` databases.
* Integer parsing errors (`NcbiTaxId`, `Length`, `SV`, `EV`, `PE`, `NumberOfEntries`) now raise `PeffParseError`.
* `Length` mismatch between tag and actual sequence now emits a `UserWarning`.
* `write_peff()` now raises `PeffWriteError` for `None` header or entries with empty `prefix`, `db_unique_id`, or `sequence`.
* Added GitHub Actions CI workflow (Python 3.12 and 3.13).
* Added official PEFF example files as test fixtures.

## [0.1.0] (2026-03-18)

* First release on PyPI.
