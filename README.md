# Army Enigma, 1941

This is a working cryptanalysis notebook for the seven messages on [CryptoCellar's list dated 9 December 2026](https://www.cryptocellar.org/bgac/1941-msg-list-unbroken.html). The time window was 18 December 2026 at 18:19:15 UTC through 19 December at 00:19:15 UTC. All files are local. No solution has been sent to an archive or to a third party.

* Read [KLJBO_FINDINGS.txt](KLJBO_FINDINGS.txt) for the latest follow-up status on KLJBO (probable key / partial break, not yet verified), [RESULTS.md](RESULTS.md) for the original 6-hour outcome and priorities, [LABBOOK.md](LABBOOK.md) for the dated research record, sources, false leads and debugging, and [results/INDEX.md](results/INDEX.md) for the search inventory.
* [data/messages.json](data/messages.json) contains the seven working transcriptions and several additional examples. The labels identify records. Only the body goes through the rotors. The two three-letter header groups are processed separately.
* [sources/spruch](sources/spruch) holds original facsimiles. The HTML and research papers in [sources](sources) preserve the readings used here. [sources/archive](sources/archive) holds other surviving documents, including US National Archives microfilm. The OCR is only a finding aid. PDF references in the lab book count pages from one. JPEG suffixes are the archive's own frame identifiers.
* [logs/jobs.txt](logs/jobs.txt) records background launches, UTC, process identifiers, log names and command arguments. See matching .log and .err files and the notes for interactive tests, retries and failed pilots. A line in jobs.txt alone does not show completion.
* [results/search-jobs.csv](results/search-jobs.csv), [results/menu-jobs.csv](results/menu-jobs.csv), [results/reviews.csv](results/reviews.csv) and [results/inventory.json](results/inventory.json) separate settings, crib jobs and secondary checks. Review files contain speculative readings. Numeric rankings are not probabilities.

## Independent verification

Use an ordinary Service Enigma I with the identity entry wheel, reflector B unless specified, wheel order from left to right, and rings A = 01 through Z = 26. The display is set **before** pressing the first key. Stepping is simultaneous, with the middle wheel able to advance on consecutive presses. At the clear three-letter display, type the encrypted triplet to obtain the proposed message start. Reset all three windows to that start before processing the body.

The working archive stores uppercase ungrouped letters. A hyphen is a missing observation and consumes a keypress. Exact replay means identical letters, in order, across the whole ungrouped body plus the header check. In a damaged record a dash establishes no letter. A replay of the legible positions alone stays classified as partial. Preserve every observed letter and any editorial restoration separately. To check a key, supply its proposed start and exact raw reading. The following is a **previously solved control**.

~~~powershell
$py = '.\.venv\Scripts\python.exe'
& $py src/replay.py JBIYH 541 EXT 'AU BI CY ET FL HK MP NR OX QV' --start TZU --text WEGENFXRNVJREQSTOERUNGTABESMELDUNGSOFORTDURQFUNKHQERHER
~~~

[replay.py](src/replay.py) checks the local rotor implementation against the separately implemented py-enigma package, shows both strings and their SHA-256 hashes, and identifies every conflicting slot. Exit 0 denotes a supplied full-body and header match. Exit 1 denotes a mismatch. Exit 2 indicates incomplete evidence or a self-derived round trip. Run `& $py src/replay.py test` for positive and negative controls in [results/replay](results/replay). Enigma is reciprocal. Decrypting a ciphertext and retyping whatever comes out will succeed under arbitrary keys. Historical corroboration and comparison with alternatives remain essential even when both implementations agree.

## Running the software

The saved environment uses 64-bit Windows, Python 3.12, an AVX2-capable Ryzen 7 3700X and an RTX 2080 SUPER with an OpenCL driver. Normal analysis of saved files needs no network. For a new copy on a similar machine, start in this directory. Keep the saved .venv if it already works.

~~~powershell
py -3.12 -m venv .venv
$py = '.\.venv\Scripts\python.exe'
& $py -m pip install -r requirements.txt
.\build.ps1 -Test
~~~

[build.ps1](build.ps1) builds the native DLLs with the pinned Zig package. Select a compatible Zig target via `-Cpu` on different hardware. Avoid rebuilding the active DLLs while an experiment is running. The script accepts a different destination such as `-Destination build\recheck` for a separate compile. The normal tests use the DLLs in build. Assertions are part of the checks, so use a normal Python invocation without `-O`. GPU code is compiled at runtime. Random seeds, models, kernel parameters and hashes are saved with runs. Different GPU compilers or floating-point implementations may change a stochastic trajectory. Integer replay does not depend on them. The archive OCR utilities also use Tesseract with German language data. Those utilities are separate from the cipher code.

## Resuming without repeating work

1. In PowerShell, set `$py = '.\.venv\Scripts\python.exe'`. Run `& $py src/ledger.py` to rebuild the inventory from the saved files. Read the plan and log for the tag of interest.
2. Run `& $py src/resume.py` to display the incomplete or planned runs. It only reads files. With one or more tags and an explicit new future UTC cutoff it prints the corresponding PowerShell commands for inspection. For example, `& $py src/resume.py r-roll --until $newUtcCutoff` expects a string in ISO 8601 form with the +00:00 timezone. No follow-on run is scheduled. The old built-in stop times belong to the original session.
3. Keep the same tag and same scientific parameters for a continuation. Keep just one writer per tag. The order-based searches skip completed three-digit .npz files. The crib searches skip zero-based job IDs in journal.jsonl. Only use a new tag for a changed model, seed, hypothesis or scientific domain. Aborting halfway through an order can require rerunning that single order. A temporary file is not a checkpoint.
4. A file named STOP in a campaign directory is a manual pause request for scripts that check it. Preserve it under another name to lift that pause on a future authorized run. Check the source and run log for the tag before resuming. Trials and plans do not establish negative results for any untested settings.
5. After extending a run, repeat its review commands from jobs.txt. Most review stages reuse their existing per-order files. Do not compare the results of mismatched option sets in the same review directory. Rebuild the inventory again. A complete search row refers to the specified inputs, independent of whether all review stages have run.

## File and method guide

| Method | Working files and interpretation |
|---|---|
| Reference | [machine.py](src/machine.py), [paths.py](src/paths.py), [replay.py](src/replay.py). A path combines a turnover schedule and three effective core offsets. One path can have many physical display and ring realizations. |
| Search by rotor path | [search.py](src/search.py), [stripe.py](src/stripe.py), [lanes.py](src/lanes.py). The “no” group has no internal slow-wheel motion after the first press. The “slow” group covers the remaining schedules. Plugboard search uses simulated annealing. It can fail even at the correct path. |
| Search by physical settings | [jsearch.py](src/jsearch.py), [jointlanes.py](src/jointlanes.py), [lines.py](src/lines.py). Conditional lists of starts and rings. The indicator and body are separate streams sharing the same machine. The latter search also checks each terminal board against contextual clues. |
| Missing positions | [drift.py](src/drift.py), [jgap.py](src/jgap.py), [reslot.py](src/reslot.py), [drop.py](src/drop.py). Two extra gaps are a hypothesis for RXPSB. Positions in dynamic alignment output count original body slots before each insertion, including existing dashes. A lost segment after encipherment is distinct from a word misspelled before typing. |
| Exact constraints | [bombe.py](src/bombe.py), [cribs.py](src/cribs.py), [twins.py](src/twins.py), [anchor.py](src/anchor.py). Local plug constraints, repeated plaintext, propagation of reciprocal assignments and completion to ten pairs. Some runs also restrict the physical starts and rings. |
| Damaged guesses | [covers.py](src/covers.py), [rolling.py](src/rolling.py), [multicrib.py](src/multicrib.py), [scatter.py](src/scatter.py). A covering design proves coverage only for its stated errors, placements and machine assumptions. Scattered samples have no such guarantee. |
| Candidate files | Arrays normally store ids, boards and score in descending score order. A board is a 26-byte permutation with A = 0. Physical searches also store physical, which [anchor.setting](src/anchor.py) converts with the choices in settings.json. A local menu file can instead hold incomplete boards with 255 meaning unknown. Use its recorded plan to expand them. Read .npz files with allow_pickle=False. |
| Review | [rank.py](src/rank.py), [lex.py](src/lex.py), [fuzzy.py](src/fuzzy.py), [wire.py](src/wire.py), [pattern.py](src/pattern.py), [consensus.py](src/consensus.py), [neighbor.py](src/neighbor.py), [physical.py](src/physical.py). Separate raw readings, hypothesized word divisions and replacements, recurrence, and exact header checks. Multiple saved boards per path are allowed only on the focus side of consensus. |
| Calibration | [lxaudit.py](src/lxaudit.py), [auditfast.py](src/auditfast.py), [noise.py](src/noise.py), [balance.py](src/balance.py). Conditional counts and empirical diagnostics. Calibration with related solved messages is not a blind trial. |

The [control data](data/controls.json) contain already solved messages. A value in a field called pt is the machine reading under published or inferred settings and may include original transmission errors. Some recorded indicators disagree with the accepted body settings. The program distinguishes those conditions. [Source versions](src/versions) preserve earlier solver variants where applicable. The lab book records limitations that cannot be inferred from a single saved array.

## Additional search and audit tools

* [compact.py](src/compact.py) reads the eight-byte records in a campaign's terminal directory. Each row is a setting in the order defined by jsearch.enumerated, each column a restart if archived in full, or just the best board if archive_winners is set. Use [contextual.py](src/contextual.py) and [passage.py](src/passage.py) on the jointlanes runs. The latter reads the whole compact archive. It checks overlap with the solved corpus, proposed corrections and vocabulary. Phrases discovered in this way are suggestions only.
* [allgap.py](src/allgap.py) independently solves the two-gap alignment for every saved winner. [gapfix.py](src/gapfix.py) changes plugboards at a fixed physical key, re-optimizing the gap placements using four-grams. [verifygap.py](src/verifygap.py) steps the physical windows and checks every resulting readable character and the indicator. A score in a physical search includes 100,000 per matching indicator letter. Always compare like scoring functions and message lengths.
* [radius.py](src/radius.py) takes a frozen list from the data directory. A radius of four searches all ten-lead boards sharing at least six pairs with the input, subject to that indicator and fixed physical settings. [focus.py](src/focus.py) selects new lists. The actual lists are kept alongside the source data for reproducibility. Do not rebuild them from a later set of search results. [discontinuity.py](src/discontinuity.py) tests mid-message display changes as an error hypothesis.
* [checks.py](src/checks.py) runs the control suite on separate copies of input files and executables. See [logs/control-23.log](logs/control-23.log). The historical control examples test software and sensitivity. They do not count toward any of the seven.
* [manifest.py](src/manifest.py) creates [CHECKSUMS.sha256](CHECKSUMS.sha256). Run `& $py src/manifest.py --check` for a fresh SHA-256 comparison before changing the dataset. A quick check with `--incremental` reuses entries of the same byte length and file timestamp. Its cache is in tmp. The inventory covers root research documents, source, stored references, data, regular logs, top-level DLLs and results. It excludes the checksum file itself, its own execution logs, temporary work, package caches, the virtual environment and portable copies.

