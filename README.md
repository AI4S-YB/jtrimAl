# trimAl Java

**Java 11 port of trimAl v1.5.1**, with the `trimal`, `readal` and `statal` command-line
tools. The implementation is Java-only: no JNI, no invocation of the C++ binary at
runtime, and no external runtime dependencies.

The objective is to preserve the reference executable's observable behavior:
alignment bytes, statistical formatting, sequence/column selection, error messages
and exit codes. Successful differential tests establish compatibility for the tested
inputs—not an unconditional guarantee for every possible input or reference build.

## Reference version

- Upstream: https://github.com/inab/trimal
- Pinned tag: `v1.5.1`
- Commit: `d637091abe33595775f40480970d1a18d87a7bcb`
- CLI version: `trimAl v1.5.rev1 build[2025-11-25]`
- Oracle: Linux x86-64, `g++ 11.4.0`, `-Wall -O2` on Ubuntu 22.04.

All 24 acquired C++ source/header/makefile blobs match the pinned tag. Exact source
fingerprints and the tag comparison are in `verify/reference*.json`, and CI re-checks
the blobs on every run.

The reference's float bits are relative to the environment it was built in, and that
was measured ([verify/reference-environments.json](verify/reference-environments.json)):
a reference built on Ubuntu 24.04 (glibc 2.39, GCC 13) prints the same bits as one
built on 22.04, and the port matches both, probe for probe. On Ubuntu 26.04 (glibc
2.43, GCC 15) it does not: `log10f` became a correctly rounded implementation, and
GCC 15 contracts one accumulation into a fused multiply-add. The port is the 22.04
reference, which is also the 24.04 one, and CI is pinned to that image.

The port is built and verified by a behavior-first, oracle-driven method, written up
in [docs/method.md](docs/method.md): algorithms retain the original float/double
promotion points, unstable quicksort permutations and output stream state, and glibc
`expf/log10f` behavior is ported explicitly rather than assumed to match Java double
arithmetic followed by a float cast.

## Build and run

A JDK 11 or newer is required; Maven is not, the build goes through the Maven
wrapper:

```bash
java/mvnw -f java/pom.xml package        # Windows: java\mvnw.cmd -f java/pom.xml package
java -jar java/target/trimal.jar --version
```

`package` also runs the unit tests, a golden gate of 1,740 recorded reference
cases among them; skip them with `-DskipTests`. For reproducible builds, use a
clean checkout with the same platform, JDK and Maven wrapper. Do not share
`target/` between Windows and WSL: Maven can reuse a `pom.properties` file with
different line endings. JDK 11 and JDK 21 can also produce different class files,
so verification records name the exact JAR hash and the build JDK.

Linux, WSL or Git Bash launchers:

```bash
bash java/trimal -in alignment.fasta -out trimmed.fasta -automated1
bash java/readal -in alignment.fasta -phylip -out alignment.phy
bash java/statal -in alignment.fasta -sgc -ssc
```

Windows launchers: `java\trimal.cmd`, `java\readal.cmd`, `java\statal.cmd`.
`JAVA_HOME` is honored when set; otherwise `java` must be on `PATH`.

All three main classes are in the same JAR:

```bash
java -cp java/target/trimal.jar trimal.TrimAl -h
java -cp java/target/trimal.jar trimal.ReadAl -h
java -cp java/target/trimal.jar trimal.StatAl -h
```

Example manual trimming and selection:

```bash
bash java/trimal -in alignment.fasta -out trimmed.fasta -gt 0.9 -cons 60 -w 3
bash java/trimal -in alignment.fasta -out selected.fasta -selectcols '{' 0,2,10-15 '}'
bash java/trimal -in alignment.fasta -out trimmed.fasta -strictplus -htmlout summary.html
```

The braced selection syntax is intentional: it matches the original CLI. Options
such as `-nogap`, `-automated2`, `-colscore`, `-mw` and `-identity` do **not** exist in
this pinned reference and are rejected rather than added as compatibility aliases.

## Implemented functionality

- FASTA, CLUSTAL, NBRF/PIR, NEXUS, PHYLIP sequential/interleaved, PHYLIP-PAML and MEGA
  parsing/writing, including truncated-name variants and original whitespace.
- `-nogaps`, `-noallgaps`, `-gappyout`, `-strict`, `-strictplus`, `-automated1`.
- Manual gap/similarity/consistency thresholds, minimum coverage, half-windows,
  block sizes, terminal boundaries, complementary selection and column mappings.
- Sequence overlap filtering, representative clustering and identity thresholds.
- Multiple-alignment consistency comparisons, forced reference selection, default
  and user-defined similarity matrices.
- CDS backtranslation and original stop-codon handling options.
- Original HTML summary/color output.
- `readal` format/type/info/reverse/ungapped conversion and `statal` statistics.

## Verification

Equality here means equality of everything a run produces: exit status, stdout,
stderr and every written file, compared byte for byte. No whitespace, precision or
line-ending normalization is applied anywhere.

### One driver, one record

```bash
bash verify/run_all.sh
```

builds the JAR with the unit tests enabled and runs `verify/run_full.py`, which
sequences every gate on that one build. Before the first gate and after the last, the
driver records the commit and whether the tree is clean; before the first it also
records the JAR's SHA-256 and the JDK that compiled it, the reference binaries'
SHA-256 and versions and the toolchain; per gate it keeps the log, the exit status,
the seconds, the priority it ran at and the system load. `verify/validation_summary.py`
turns that record into
[verify/validation-summary.json](verify/validation-summary.json) and renders the
tables below from it, so a number in them is never typed by hand. The summary refuses
a run made in a dirty tree, a run during which the tree changed, runs that verified
different JARs or different reference binaries, and any run with a failure. It does
accept runs of several commits when the build is the same — after a change to a
corpus, say, only the gates that read it are re-run — and then every gate names the
commit and the run it comes from.
[verify/README.md](verify/README.md) lists every gate and shows how to run one on its
own.

### Results

These numbers describe the JAR named in the provenance below, not other builds.
For newer commits, see the [CI runs](https://github.com/AI4S-YB/jtrimAl/actions/workflows/ci.yml).

<!-- verification-table:start -->
| Suite | Strict byte/bit matches | Separately recorded differences | Reference rc 0 / nonzero |
|---|---:|---|---|
| Main `trimal` CLI — quick matrix | 502 / 508 | 6 native UB/crash paths | 441 / 67 |
| Main `trimal` CLI — extended matrix | 779 / 790 | 11 native UB/crash paths | 657 / 133 |
| Main `trimal` CLI — legacy baseline | 113 / 117 | 4 native UB/crash paths | 76 / 41 |
| Main `trimal` CLI — scale (3,583-sequence real data + 4×60,000-column wide) | 8 / 8 | None | 8 / 0 |
| `readal` / `statal` CLI | 474 / 475 | 1 native UB/crash path | — |
| Boundary/alignment audit (parse, writers, edge shapes, round trips) ‡ | 481 / 605 | 124 native UB/crash paths | — |
| Direct-source probes (matrix order, locale, 96 identity alignments) | 3 / 3 | None | — |
| Loader fuzz (three labels × 180 mutations) | 540 / 540 | None | 379 / 161 |
| CLI argument fuzz (two random labels and one accepted-shape label, 400 vectors each) | 1,111 / 1,200 | 89 native UB/crash paths | 307 / 893 |
| Downloaded real data: Pfam-A.seed top-10 families | 40 / 40 | None | 40 / 0 |
| Downloaded real data: 8 eggNOG5 Bacteria clusters and the truncated head of a ninth (plus its unaligned remainder) | not run | — | — |
| Downloaded real data: Pfam-A.full mega-families (up to 366K sequences) | 30 / 30 | None | 30 / 0 |
| `readal` conversions on the eggNOG clusters | 91 / 91 | None | 90 / 1 |
| `statal` statistics on the eggNOG clusters | 64 / 64 | None | 63 / 1 |
| Thread determinism (4 workloads × 6 thread settings) | all byte-identical | None | — |
| Windows: full quick matrix (Windows Java vs Linux reference) | 502 / 502 | None | — |
| Windows: full extended matrix (Windows Java vs Linux reference) | 779 / 782 | 3 native UB/crash paths | — |
| Windows: CLI smoke + companions (Windows Java vs Linux reference) | 96 / 96 | None | — |
| Numeric module oracle (bit-level, incl. parallel paths) | 8,219 / 8,219 | None | — |
| Float math oracle (bit-level: the float overloads and the two double pow() sites) | 492,300 / 492,300 | None | — |
| Native undefined-behaviour observations (repeated native runs vs Java) | 18 / 18 | 15 additional UB observations | — |
| Reference coverage check (reachable methods and CLI options) | 140 / 140 | None | — |
| JUnit compatibility tests outside Maven | 34 / 34 | None | — |
| Golden CLI gate: recorded reference output, port run in-process in `mvn test` | 1,740 / 1,740 | None | — |
| Integrated JUnit (`mvn test`), the golden gate included | 1,775 / 1,775 | None | — |
<!-- verification-table:end -->

<!-- verification-provenance:start -->
**Provenance.** Recorded by `verify/run_full.py`. The full record is [verify/validation-summary.json](verify/validation-summary.json), where every gate names the commit and the run it comes from.

- Build: commit `5fae2de335`; JAR SHA-256 `a3b08d5a831b89d9` (147,131 bytes), compiled by JDK 11.
- Reference: readal `20642c44dd40`, statal `9d0b4508bf74`, trimal `c3204299303d`, built from the pinned source with g++ (Ubuntu 11.4.0-1ubuntu1~22.04.3) 11.4.0.
- Environment: Linux 5.15.153.1-microsoft-standard-WSL2, ldd (Ubuntu GLIBC 2.35-0ubuntu3.18) 2.35, openjdk version "11.0.33.1" 2026-11-17.
- Load average (1 minute, 32 cores) at the start of each timed gate: scale 0.83, Pfam-A.full 1.5. The timings compare successive processes on the same host; they are not a portable speed guarantee.
- **Partial record.** No completed result in this record for `eggnog`.

Runs (local time):

- `run-20261212-154549`: 25 gates, `unit` to `windows_companions`; the lowest priority (nice 19); 15:45–16:01.
- `run-20261212-163114`: 1 gate, `scale`; normal priority; 16:31–16:41.
- `run-20261212-164105`: 1 gate, `pffull`; normal priority; 16:41–16:53.
- `run-20261212-165309`: 1 gate, `readal_big`; normal priority; 16:53–16:54.
- `run-20261212-165400`: 1 gate, `statal_big`; normal priority; 16:54–17:25.
<!-- verification-provenance:end -->

### How to read the table

- A *strict match* is a case whose reference run and port run produced the same exit
  status, the same stdout and stderr and the same files, byte for byte.
- *Native UB/crash paths* are cases in which the reference reads past an array or
  crashes. What the port does there is a defined behaviour, listed under
  [safety divergences](#safety-divergences-not-byte-compatible-successes); it is not
  a match and is never counted as one. A vector carries its crash tag only for as
  long as the reference really crashes on it: on a run where it exits normally, the
  vector is compared strictly.
- The last column splits the reference runs by exit status where the harness records
  it. Status 0 is not always proof of useful output: some native errors return 0.
  The detailed reports also count status-0 cases that wrote files. A differential
  suite with no status-0 case fails unless explicitly declared error-only. That
  check exposed a Pfam-A.seed corpus that had lost its gaps and two companion
  manifests that used options the tools do not have.
- The suites overlap; the counts are reported per suite and never summed into one
  coverage figure.
- ‡ Six cases of the boundary audit — a backtranslation whose selection of columns or
  sequences is empty — sit on undefined behaviour on which the reference crashes in
  about half of the runs and exits normally in the others (measured: 10 to 13 crashes
  in 20 runs, per case). Whenever it exits normally, its output is byte-identical to
  the port's. Those cases are therefore strict matches in some runs and native crash
  paths in others; the two together are always 605.

### What the gates are

- **Differential matrices.** `trimal` on generated and reference inputs. The quick
  matrix keeps the original error-path baseline and adds every valid option; the
  extended matrix adds full input×output format grids, parameter sweeps, custom and
  alternative similarity matrices, backtranslation codon variants, five-alignment
  consistency sets and edge-shape alignments (1 sequence, 1–2 columns, gapless, 50 %
  gaps, clustering ties, duplicate names, 80-character headers, CRLF, missing final
  newline), and finally every method, statistic, format and modifier without an input
  alignment and on files with no and with one sequence.
- **Fuzz.** Three labels of 180 mutated real files (truncations, byte flips, line
  surgery, CRLF, control bytes, and load-preserving edits such as rewrapped sequences
  and edited headers) and three labels of 400 argument vectors. Rejected inputs
  matter as much as accepted ones: their error messages are compared byte for byte.
- **Golden CLI gate.** The reference's own output for the strictly matching cases is
  recorded under `java/src/test/resources/golden/`, and `mvn test` runs the port
  in-process on the same arguments. It needs neither the reference binaries nor
  Linux, which is what makes the port testable on platforms the reference cannot be
  built for; CI runs it on Linux, Windows and macOS with JDK 11, 17 and 21.
- **Oracles.** Bit-level comparisons against the real C++ modules, the float
  overloads of `expf`/`log10f` over 292,300 values, and the two places where the
  port calls double `pow()` over 200,000.
- **Coverage.** A machine check that every method the reference defines and can
  reach, and every CLI option of the three tools, has a counterpart in the port.
- **Real data.** Pfam-A.seed families, eight eggNOG5 Bacteria clusters and the
  truncated head of a ninth, and the mega-families of a Pfam-A.full window, each
  corpus pinned by the SHA-256 of its files.

### Scale validation

The four heaviest jobs — `strict`, `strictplus`, `automated1` and
`gappyout -htmlout` on a 3,583-sequence, 7,287-column real eggNOG alignment
(O(sequence-count² × columns) conservation plus the HTML column walk) — are kept out
of the quick matrix and run on their own, together with the two gap statistics and
two format conversions of a 4-sequence, 60,000-column alignment:

```bash
python3 verify/run_full.py --only scale
```

They are excluded from the quick gate purely for runtime; a timeout still counts as a
failure.

<!-- scale-table:start -->
| Job | Reference | Java | Reference / Java |
|---|---:|---:|---:|
| `example.014.AA.EggNOG.COG0591.fasta -strict` | 51.8 s | 4.53 s | 11× |
| `example.014.AA.EggNOG.COG0591.fasta -strictplus` | 52.2 s | 4.83 s | 11× |
| `example.014.AA.EggNOG.COG0591.fasta -automated1` | 80.8 s | 6.33 s | 13× |
| `example.014.AA.EggNOG.COG0591.fasta -gappyout -htmlout` | 385 s | 5.8 s | 66× |
| `wide_60k.fa -sst` | 0.019 s | 0.141 s | 0.13× |
| `wide_60k.fa -sgt` | 0.01 s | 0.078 s | 0.13× |
| `wide_60k.fa -fasta` | 0.01 s | 0.069 s | 0.14× |
| `wide_60k.fa -phylip` | 0.01 s | 0.069 s | 0.14× |
| **total** | **569.7 s** | **21.8 s** | **26×** |
<!-- scale-table:end -->

Three changes deliver this while keeping every output byte identical: the
O(sequence-count² × columns) statistics loops run in parallel across rows/columns
with per-unit serial accumulation order (`-Dtrimal.threads=1` forces the plain serial
loop), the HTML writers precompute each column once per output block, and file-backed
writers batch their writes instead of issuing one flush syscall per line the way C++
`endl` does. The thread determinism gate is the proof that they change no byte.

### Mega-family scale (Pfam-A.full, up to 366,230 sequences)

The largest tier streams a 500 MiB prefix window of **Pfam-A.full** (the 40.5 GB
official alignment archive) and extracts six mega-families — the largest, `7tm_1`
(GPCR), holds **366,230 sequences × 3,489 columns ≈ 1.28 billion cells**, 34× the
sequences and 53× the cells of the biggest eggNOG cluster. Only O(n × L) methods
apply here: the sequence-identity statistic would need an n² matrix (537 GB as
floats) and about 2×10¹⁴ residue comparisons, in either implementation.

<!-- mega-table:start -->
| Family — method | Reference | Java | Reference / Java |
|---|---:|---:|---:|
| `pffull_01_7tm_1.fasta -gappyout` | 78.3 s | 51.6 s | 1.5× |
| `pffull_01_7tm_1.fasta -noallgaps` | 81.0 s | 49.9 s | 1.6× |
| `pffull_01_7tm_1.fasta -fasta` | 52.5 s | 14.4 s | 3.6× |
| `pffull_01_7tm_1.fasta -sgc` | 60.4 s | 16.4 s | 3.7× |
| `pffull_01_7tm_1.fasta -sgt` | 63.6 s | 15.4 s | 4.1× |
| all 30 cases | 8.0 min | 3.8 min | 2.1× |
<!-- mega-table:end -->

On `7tm_1` even the plain FASTA conversion reads and writes roughly 1.3 GB. The
speed-up depends on the filesystem: the reference flushes output line by line,
so a mounted drive can magnify the cost. Compare the two implementations within
one timing run, not across filesystems or machines.

## Preserved quirks and explicit differences

### Preserved observable quirks

- Default output reproduces C++ significant-digit formatting; precision,
  fixed-point and left/right flags persist between statistics tables.
- Custom quicksort retains tie permutations relevant to cluster representatives;
  it is implemented iteratively so a near-sorted 100k-column input cannot exhaust
  the thread stack.
- PHYLIP3.2/PAML and NEXUS writer quirks, original title lines, PIR terminators,
  row grouping, trailing spaces, blank lines and LF endings are preserved.
- No automatic uppercasing of input sequence bytes or `.`/`-` conversion is added.
  UTF-8 command-line paths and comparison-list paths are distinct from alignment
  text, whose bytes are preserved. Unix filenames that are not valid UTF-8 are
  outside this compatibility guarantee.
- Original CLI option order, mutual exclusions, misspelled messages and late error
  paths are retained, including some late errors returning status 0.
- Some numeric undefined behavior is emulated for this exact reference build:
  the all-above-threshold conservation read resolves to zero; AA use of the
  15×15 alternative matrix reads its observed contiguous linker layout. These are
  **reference-build observations**, not portable C++ guarantees.

### Safety divergences, not byte-compatible successes

Where the reference reads unallocated memory or dereferences a null pointer, the
port does something defined instead. These inputs are recorded as known divergences
with their exit status, streams and files kept, and are never counted as matches.

1. **Trimming a CLUSTAL, MEGA or PHYLIP input can crash the original.** Its `seqsInfo`
   pointer is NULL, but gap filtering, sequence selection, clustering and overlap
   filtering dereference it. The port uses empty auxiliary headers and goes on.
2. **Empty-alignment `-colnumbering` prints an arbitrary native integer.** The original
   reads beyond a zero-length array; the port prints an empty `#ColumnsMap` line. This
   narrowly defined difference is separately classified with rc/stderr/files checked.
3. **Malformed CRLF compare lists can trigger a native double-free.** The port retains
   the same failed-load message but returns a defined error rather than adding a
   glibc abort diagnostic. The companion suite records this separately.
4. **An empty comparison set, without `-forceselect`.** The original runs its
   comparison on a zero-element array and crashes; the port reports that the set
   lists no alignment and exits.
5. **A similarity matrix that did not load.** `trimal` ignores the failed load and
   dereferences the empty matrix as soon as a method needs it. The port reports the
   failure with the message `statal` uses for it and exits.
6. **`-htmlout` after a method returned nothing** (for example with contradictory
   manual boundaries). The original dereferences a null pointer; the port goes on as
   it does without `-htmlout`.
7. **Options with no input alignment, or with no sequence left to cluster.** The
   original indexes empty arrays: a consistency threshold, `-maxidentity`, a method
   with `-htmlout`. The port prints the reference's warning where the reference has
   one for the neighbouring case, and exits.
8. Zero-column slope, short-alignment and CDS edge cases avoid unsafe Java indexing
   where the source would perform undefined C++ memory accesses. The boundary audit
   records the actual native observations and the port's result without counting them
   as successful byte matches.
9. **Some of these crashes are not deterministic.** On six audit cases (a
   backtranslation with an empty selection) the reference segfaults in about half of
   the runs and exits normally in the rest. The port always takes the path the
   reference takes when it survives, and its output is byte-identical to it there.

There is no blanket normalization or SKIP rule hiding a reference-success versus
port-missing-output bug: a tagged vector is compared strictly on every run in which
the reference does not crash, and a difference on a vector without a tag fails its
gate.

## Project layout

```text
java/       Maven project, source, JUnit tests, recorded reference output and launchers
verify/     pinned reference metadata, fixtures, differential runners, fuzz gates and oracles
docs/       the method (method.md) and the initial source-archaeology reports
licenses/   retained third-party licenses
upstream/   local reference source/data snapshot; ignored by Git
```

## License

GPL-3.0-or-later; see [LICENSE](LICENSE) and [NOTICE.md](NOTICE.md). Adapted tracy-java
utilities retain their BSD-3-Clause notice. Ported glibc float algorithms retain
their LGPL-2.1-or-later/Sun notices. The corresponding licenses are included in the
JAR's `META-INF` directory. Distribution requires respecting the applicable source
and notice obligations; the reference executable is not a runtime dependency.
