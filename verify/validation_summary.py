#!/usr/bin/env python3
#
# SPDX-License-Identifier: GPL-3.0-or-later
# This file is part of the trimAl Java port verification tooling
# (https://github.com/inab/trimal, GPL-3.0-or-later).
#

"""Turn run_full.py records into the committed summary and the README tables.

    python3 verify/validation_summary.py                  # newest complete run
    python3 verify/validation_summary.py --run DIR [--run DIR ...]
    python3 verify/validation_summary.py --other-build DIR [--other-build DIR ...]
    python3 verify/validation_summary.py --allow-partial  # accept a run that lacks gates
    python3 verify/validation_summary.py --render         # rewrite the README tables

A record is verify/work/run-<timestamp>/gates.json: one entry per gate with its exit
status, seconds, load, report and a compact summary, and what the tree was when the run
started and when it had ended. Several records may be merged when they verified the same
build - the same JAR and the same reference binaries - even from different commits (a
corpus changes, and only the gates that read it are re-run); every gate then names the
commit and the run it comes from. Refused: a run made in a dirty tree, a run during which
the tree changed, and any run with a failure, so the summary always describes one exact
build.

The same sources compiled by another JDK are another JAR: each JDK reproduces its own
bytes, and two JDKs do not produce the same ones. Runs of such a JAR are given with
--other-build. They are held to the same standard, listed apart, and a failure in them
counts like any other.

A known native divergence is never counted as a match. `gated_failures` counts one
entry per failing gate and must be zero to publish a successful summary. Failed test
or comparison counts are reported separately; overlapping receipts are rejected.

The README tables live between `<!-- verification-table:start -->` / `:end -->`,
`<!-- verification-provenance:... -->`, `<!-- scale-table:... -->` and
`<!-- mega-table:... -->` markers; `--render` replaces only what is between them, so
no number in those tables is typed by hand.
"""
import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "verify"))

import run_full  # noqa: E402  (GATE_NAMES)

WORK = ROOT / "verify" / "work"
OUTPUT = ROOT / "verify" / "validation-summary.json"
README = ROOT / "README.md"

# label, gates, how to read the summary
ROWS = [
    ("Main `trimal` CLI — quick matrix", ["quick"]),
    ("Main `trimal` CLI — extended matrix", ["extended"]),
    ("Main `trimal` CLI — legacy baseline", ["legacy"]),
    ("Main `trimal` CLI — scale (3,583-sequence real data + 4×60,000-column wide)", ["scale"]),
    ("`readal` / `statal` CLI", ["companions"]),
    ("Boundary/alignment audit (parse, writers, edge shapes, round trips) ‡", ["audit"]),
    ("Direct-source probes (matrix order, locale, 96 identity alignments)", ["probes"]),
    ("Loader fuzz (three labels × 180 mutations)", ["fuzz", "fuzz2", "fuzz3"]),
    ("CLI argument fuzz (two random labels and one accepted-shape label, 400 vectors each)",
     ["argfuzz", "argfuzz2", "argfuzz3"]),
    ("Downloaded real data: Pfam-A.seed top-10 families", ["pfam"]),
    ("Downloaded real data: 8 eggNOG5 Bacteria clusters and the truncated head of a ninth "
     "(plus its unaligned remainder)", ["eggnog"]),
    ("Downloaded real data: Pfam-A.full mega-families (up to 366K sequences)", ["pffull"]),
    ("`readal` conversions on the eggNOG clusters", ["readal_big"]),
    ("`statal` statistics on the eggNOG clusters", ["statal_big"]),
    ("Thread determinism (4 workloads × 6 thread settings)", ["threading"]),
    ("Windows: full quick matrix (Windows Java vs Linux reference)", ["windows_quick"]),
    ("Windows: full extended matrix (Windows Java vs Linux reference)", ["windows_extended"]),
    ("Windows: CLI smoke + companions (Windows Java vs Linux reference)",
     ["windows_smoke", "windows_companions"]),
    ("Numeric module oracle (bit-level, incl. parallel paths)", ["numeric"]),
    ("Float math oracle (bit-level: the float overloads and the two double pow() sites)",
     ["math"]),
    ("Native undefined-behaviour observations (repeated native runs vs Java)", ["ub"]),
    ("Reference coverage check (reachable methods and CLI options)", ["coverage"]),
    ("JUnit compatibility tests outside Maven", ["numeric_junit"]),
]
# gates whose seconds are printed in the README
TIMED = (("scale", "scale"), ("pffull", "Pfam-A.full"))


def load_run(directory):
    path = Path(directory)
    if path.is_dir():
        path = path / "gates.json"
    if not path.is_file():
        raise SystemExit("no gates.json under " + str(directory))
    return json.loads(path.read_text(encoding="utf-8"))


def fingerprints(provenance):
    return {name: info["sha256"] for name, info in sorted(provenance["reference_binaries"].items())
            if info}


def tree_problem(record, allow_dirty):
    """Why a record does not describe one unchanged clean tree, or None."""
    start, end = record["provenance"], record.get("tree_at_end")
    if start["dirty_files"] and not allow_dirty:
        return "it was made in a dirty tree (%d file(s); --allow-dirty for diagnosis)" % len(start["dirty_files"])
    if not end:
        return "the tree was not recorded when the run ended (an older run_full.py, or a run that was cut off)"
    if end["commit"] != start["commit"]:
        return "the commit moved from %s to %s while its gates ran" % (
            start["commit"][:10], end["commit"][:10])
    if end["dirty_files"] != start["dirty_files"]:
        return "the worktree status changed while its gates ran"
    inputs = record.get("input_hashes_at_end")
    if inputs is not None and inputs != {"jar": start["jar"]["sha256"],
                                         "reference_binaries": fingerprints(start)}:
        return "the JAR or reference binaries changed while its gates ran"
    return None


def public_provenance(provenance):
    """The raw run keeps host and build paths; the committed record does not."""
    public = dict(provenance)
    environment = public["environment"] = dict(provenance["environment"])
    parts = environment.get("uname", "").split()
    if len(parts) >= 3:  # uname -a: system, host, kernel, ...
        environment["uname"] = " ".join(parts[:1] + parts[2:])
    public["jar"] = dict(provenance["jar"])
    path = public["jar"].get("path")
    if path and Path(path).is_absolute():
        public["jar"]["path"] = Path(path).name
    return public


def public_command(command, jar):
    """Keep the command and its arguments, without absolute machine paths."""
    if not command:
        return command
    path = jar.get("path")
    return [path if path and part.endswith("/" + path) else
            Path(part).name if Path(part).is_absolute() else part for part in command]


def unique_gate(gates, name, entry):
    if name in gates:
        raise SystemExit("gate %s appears in both %s and %s; select non-overlapping records" % (
            name, gates[name]["run"], entry["run"]))
    gates[name] = entry


def merge(directories, allow_partial, allow_dirty):
    """One record out of several run_full.py runs. They must have verified the same
    build - the same JAR and the same reference binaries - and each must come from a
    tree that was clean and stayed as it was. They may come from different commits: after
    a change to a corpus, say, only the gates that read it are re-run. Every gate then
    names the commit it ran on, and the record lists them all."""
    directories = sorted(Path(directory).resolve() for directory in directories)
    records = [load_run(directory) for directory in directories]
    for directory, record in zip(directories, records):
        problem = tree_problem(record, allow_dirty)
        if problem:
            raise SystemExit("run %s cannot be used: %s" % (directory.name, problem))
    base = public_provenance(records[0]["provenance"])
    for record in records:
        other = record["provenance"]
        if other["jar"]["sha256"] != base["jar"]["sha256"]:
            raise SystemExit("runs to merge must share one JAR: %s vs %s (another JDK's build of the "
                             "same sources goes under --other-build)" % (
                                 base["jar"]["sha256"][:16], other["jar"]["sha256"][:16]))
        if fingerprints(other) != fingerprints(base):
            raise SystemExit("runs to merge must share the reference binaries")
    base["commits"] = sorted({record["provenance"]["commit"] for record in records})
    base["runs"] = [{"run": directory.relative_to(ROOT).as_posix(),
                     "commit": record["provenance"]["commit"],
                     "nice": record["provenance"]["environment"].get("nice"),
                     "environment": public_provenance(record["provenance"])["environment"],
                     "end_input_hashes_checked": "input_hashes_at_end" in record,
                     "started": record.get("started"), "finished": record.get("finished"),
                     "gates": [entry["name"] for entry in record["gates"]]}
                    for directory, record in zip(directories, records)]
    gates, skipped = {}, {}
    for directory, record in zip(directories, records):
        for entry in record["gates"]:
            gate = dict(entry, commit=record["provenance"]["commit"],
                        run=directory.relative_to(ROOT).as_posix(),
                        command=public_command(entry.get("command"), base["jar"]))
            unique_gate(gates, entry["name"], gate)
        skipped.update(record.get("skipped", {}))
    skipped = {name: reason for name, reason in skipped.items() if name not in gates}
    absent = [name for name in run_full.GATE_NAMES if name not in gates and name not in skipped]
    if (absent or skipped) and not allow_partial:
        raise SystemExit("the run(s) do not cover: " + ", ".join(absent + sorted(skipped)))
    return base, gates, skipped, absent


def tally(name, summary):
    """(matched, compared, known differences, failed) of one gate."""
    if not summary:
        return None
    if name in ("numeric", "math"):
        return (summary.get("exact_matches"), summary.get("total"), 0,
                summary.get("production_mismatches"))
    if name == "audit":
        return (summary.get("match"), summary.get("count"),
                (summary.get("known_native_ub") or 0) + (summary.get("native_crash_safety_divergence") or 0),
                (summary.get("actual_fail") or 0) + (summary.get("timeouts") or 0)
                + (summary.get("java_exceptions") or 0))
    if name == "probes":
        return (summary.get("match"), summary.get("differential_calls"), 0,
                0 if summary.get("contracts_pass") else 1)
    if name == "ub":
        counts = summary.get("counts") or {}
        return ((counts.get("aa_exact_java_matches") or 0) + (counts.get("cut_run_exact_java_matches") or 0),
                (counts.get("aa_original_invocations") or 0) + (counts.get("cut_original_invocations") or 0),
                counts.get("known_ub_output_differences") or 0, 0)
    if name == "coverage":
        return (summary.get("ported"), summary.get("reachable"), 0, summary.get("gaps"))
    if name == "numeric_junit":
        return (summary.get("successful"), summary.get("found"), 0,
                (summary.get("failed") or 0) + (1 if summary.get("exit_code") else 0))
    if name == "unit":
        failed = (summary.get("failures") or 0) + (summary.get("errors") or 0)
        return (summary["tests"] - failed, summary["tests"], 0, failed)
    if name == "threading":
        passed = bool(summary.get("passed"))
        return (summary.get("configs", 0) if passed else 0, summary.get("configs", 0), 0,
                0 if passed else 1)
    if "pass" in summary:      # differential.py
        return (summary.get("pass"), summary.get("total"),
                (summary.get("known_divergence") or 0) + (summary.get("skip") or 0),
                summary.get("fail") or 0)
    if "passed" in summary:    # companions, windows_matrix, windows_smoke
        return (summary.get("passed"), summary.get("total"), summary.get("known_divergence") or 0,
                summary.get("failed") or 0)
    return None


def failures(gates):
    """Fail on a non-zero status, failed cases, or missing required report counts."""
    failed_gates, failed_cases = [], 0
    for name, gate in sorted(gates.items()):
        row = tally(name, gate.get("summary"))
        bad_report = name != "generate" and (row is None or None in row)
        case_failures = (row[3] or 0) if row else 0
        if gate.get("rc") != 0 or case_failures or bad_report:
            failed_gates.append(name)
        failed_cases += case_failures
    return failed_gates, failed_cases


def other_builds(directories, build, allow_dirty):
    """Runs of other JARs of the same sources, one entry per JAR. Each run is checked
    the way the main ones are, but need not cover every gate; its commit must be one of
    the commits of the main build, which is what makes it the same sources."""
    builds = {}
    for directory in sorted(Path(item).resolve() for item in directories):
        provenance, gates, _, _ = merge([directory], True, allow_dirty)
        if provenance["jar"]["sha256"] == build["jar"]["sha256"]:
            raise SystemExit("run %s verified the main build itself: name it with --run" % directory.name)
        if fingerprints(provenance) != fingerprints(build):
            raise SystemExit("runs to merge must share the reference binaries")
        for commit in provenance["commits"]:
            if commit not in build["commits"]:
                raise SystemExit("run %s was made at commit %s, which is not one of the verified "
                                 "commits: --other-build is for the same sources compiled by another JDK"
                                 % (directory.name, commit[:10]))
        entry = builds.setdefault(provenance["jar"]["sha256"], {
            "jar": provenance["jar"], "commits": [], "runs": [], "gates": {}})
        entry["commits"] = sorted(set(entry["commits"]) | set(provenance["commits"]))
        entry["runs"] += provenance["runs"]
        for name, gate in gates.items():
            unique_gate(entry["gates"], name, gate)
    result = []
    for entry in sorted(builds.values(), key=lambda item: item["jar"]["sha256"]):
        entry["failed_gates"], entry["failed_cases"] = failures(entry["gates"])
        result.append(entry)
    return result


def acceptance(gates, names):
    """(accepted, rejected) counts the reference produced for a row's gates, when
    their reports carry the harness's vacuity block."""
    accepted = rejected = 0
    seen = False
    for name in names:
        vacuity = (gates.get(name) or {}).get("summary", {}).get("vacuity")
        if vacuity:
            seen = True
            accepted += vacuity["reference_ok"]
            rejected += vacuity["error_path_only"]
    return (accepted, rejected) if seen else None


def num(value):
    return "{:,}".format(value)


def recorded(entity, keys):
    """The fields of a gate, a run or another build that the committed summary keeps."""
    return {key: entity.get(key) for key in keys}


def clock(stamp):
    """16:31 of 2026-12-12T16:31:05."""
    return stamp[11:16] if stamp else "?"


def priority(nice):
    if nice is None:
        return "priority not recorded"
    if nice == 0:
        return "normal priority"
    return "the lowest priority (nice %d)" % nice if nice >= 19 else "nice %d" % nice


def run_line(run, runs):
    others = [other for other in runs if other is not run and other["started"] and other["finished"]
              and run["started"] and run["finished"]
              and other["started"] < run["finished"] and other["finished"] > run["started"]]
    gates = run["gates"]
    what = ("1 gate, `%s`" % gates[0]) if len(gates) == 1 else (
        "%d gates, `%s` to `%s`" % (len(gates), gates[0], gates[-1])) if gates else "no gate"
    return "- `%s`: %s; %s; %s–%s%s." % (
        Path(run["run"]).name, what, priority(run["nice"]), clock(run["started"]), clock(run["finished"]),
        "; overlaps %d recorded run(s)" % len(others) if others else "")


def provenance_lines(provenance, gates, others):
    """The paragraph under the table: what exactly was verified, and where."""
    jar, environment = provenance["jar"], provenance["environment"]
    binaries = ", ".join("%s `%s`" % (name, info["sha256"][:12])
                         for name, info in sorted(provenance["reference_binaries"].items()) if info)
    commits = provenance.get("commits") or [provenance["commit"]]
    fields = environment["uname"].split()
    system = fields[0] if fields else ""
    kernel = fields[1] if len(fields) > 1 else ""
    compiler = (environment.get("gpp") or [""])[0].split(",")[0]
    lines = [
        "**Provenance.** Recorded by `verify/run_full.py`. The full record is "
        "[verify/validation-summary.json](verify/validation-summary.json), where every gate "
        "names the commit and the run it comes from.",
        "",
        "- Build: commit%s %s; JAR SHA-256 `%s` (%s bytes), compiled by JDK %s." % (
            "s" if len(commits) > 1 else "", ", ".join("`%s`" % commit[:10] for commit in commits),
            jar["sha256"][:16], num(jar["bytes"]), jar.get("build_jdk_spec") or "(not recorded)"),
        "- Reference: %s, built from the pinned source with %s." % (binaries, compiler or "g++"),
        "- Environment: %s %s, %s, %s." % (system, kernel, environment.get("glibc", ""),
                                           (environment.get("java") or [""])[0]),
        "- Load average (1 minute, %s cores) at the start of each timed gate: %s. "
        "The timings compare successive processes on the same host; they are not a portable "
        "speed guarantee." % (environment.get("cpu_count"), ", ".join(
            "%s %s" % (label, gates[name]["loadavg"][0][0]) for name, label in TIMED if name in gates
            and gates[name].get("loadavg") and gates[name]["loadavg"][0]) or "not recorded"),
    ]
    missing = [name for name in run_full.GATE_NAMES if name not in gates]
    if missing:
        lines.append("- **Partial record.** No completed result in this record for %s." %
                     ", ".join("`%s`" % name for name in missing))
    for other in others:
        lines.append("- Additional build, JDK %s (JAR SHA-256 `%s`): %s. %s." % (
            other["jar"].get("build_jdk_spec") or "(not recorded)", other["jar"]["sha256"][:16],
            ", ".join("`%s`" % name for name in run_full.GATE_NAMES if name in other["gates"]),
            "All listed gates passed" if not other["failed_gates"] else
            "**Failed gates: %s**" % ", ".join(other["failed_gates"])))
    lines += ["", "Runs (local time):", ""]
    lines.extend(run_line(run, provenance["runs"]) for run in provenance["runs"])
    return lines


def verification_table(gates):
    lines = ["| Suite | Strict byte/bit matches | Separately recorded differences | Reference rc 0 / nonzero |",
             "|---|---:|---|---|"]
    for label, names in ROWS:
        tallies = [tally(name, (gates.get(name) or {}).get("summary")) for name in names]
        if any(row is None for row in tallies):
            lines.append("| %s | not run | — | — |" % label)
            continue
        matched, compared, known, failed = (sum(row[index] or 0 for row in tallies) for index in range(4))
        if names == ["threading"]:
            matches = "all byte-identical" if not failed and matched else "MISMATCH"
        else:
            matches = "%s / %s" % (num(matched), num(compared))
        if failed:
            difference = "**%s FAILED**" % num(failed) + (
                ", %s native UB/crash path%s" % (num(known), "" if known == 1 else "s") if known else "")
        elif known:
            if names == ["ub"]:
                difference = "%s additional UB observations" % num(known)
            else:
                difference = "%s native UB/crash path%s" % (num(known), "" if known == 1 else "s")
        else:
            difference = "None"
        counts = acceptance(gates, names)
        lines.append("| %s | %s | %s | %s |" % (
            label, matches, difference, "%s / %s" % counts if counts else "—"))
    # the integrated JUnit suites come from the record's `unit` gate, never from
    # whatever surefire reports happen to be on the disk
    unit = (gates.get("unit") or {}).get("summary") or {}
    golden = unit.get("golden")
    if golden:
        lines.append("| Golden CLI gate: recorded reference output, port run in-process in `mvn test` | %s / %s | %s | — |" % (
            num(golden["cases"] - golden["failed"]), num(golden["cases"]),
            "None" if not golden["failed"] else "**%s FAILED**" % num(golden["failed"])))
    if "tests" in unit:
        failed = (unit.get("failures") or 0) + (unit.get("errors") or 0)
        lines.append("| Integrated JUnit (`mvn test`), the golden gate included | %s / %s | %s | — |" % (
            num(unit["tests"] - failed), num(unit["tests"]),
            "None" if not failed and not unit.get("mvn_rc") else "**FAILED**"))
    else:
        lines.append("| Integrated JUnit (`mvn test`), the golden gate included | not run | — | — |")
    return lines


def timings(gate):
    """[(label, reference seconds, Java seconds)] from a differential report."""
    report = (gate or {}).get("report")
    if not report:
        return []
    data = json.loads((ROOT / report).read_text(encoding="utf-8"))
    rows = []
    for case in data["cases"]:
        args = case["args"]
        source = Path(args[1]).name
        for token in args[2:]:
            if token.startswith("-") and token != "-out":
                source += " " + token
        rows.append((source, case["orig"]["seconds"], case["java"]["seconds"]))
    return rows


def timing_table(rows, title):
    lines = ["| %s | Reference | Java | Reference / Java |" % title, "|---|---:|---:|---:|"]
    reference_total = java_total = 0.0
    for label, reference, java in rows:
        reference_total += reference
        java_total += java
        lines.append("| `%s` | %.3g s | %.3g s | %.2g× |" % (label, reference, java, reference / max(java, 0.001)))
    lines.append("| **total** | **%.1f s** | **%.1f s** | **%.2g×** |" % (
        reference_total, java_total, reference_total / max(java_total, 0.001)))
    return lines


def mega_table(rows):
    """Every method of the largest family, then the total over all cases."""
    lines = ["| Family — method | Reference | Java | Reference / Java |", "|---|---:|---:|---:|"]
    largest = rows[0][0].split(" ")[0] if rows else ""
    for label, reference, java in rows:
        if label.startswith(largest + " "):
            lines.append("| `%s` | %.1f s | %.1f s | %.2g× |" % (label, reference, java, reference / max(java, 0.001)))
    reference_total = sum(row[1] for row in rows)
    java_total = sum(row[2] for row in rows)
    lines.append("| all %d cases | %.1f min | %.1f min | %.2g× |" % (
        len(rows), reference_total / 60, java_total / 60, reference_total / max(java_total, 0.001)))
    return lines


def replace_block(text, name, lines):
    start, end = "<!-- %s:start -->" % name, "<!-- %s:end -->" % name
    if start not in text or end not in text:
        raise SystemExit("README.md lacks the %s markers" % name)
    head, rest = text.split(start, 1)
    _, tail = rest.split(end, 1)
    return head + start + "\n" + "\n".join(lines) + "\n" + end + tail


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--run", action="append", type=Path, help="a run_full.py run directory")
    parser.add_argument("--other-build", action="append", type=Path, default=[], metavar="DIR",
                        help="a run of the same sources compiled by another JDK (listed apart)")
    parser.add_argument("--allow-partial", action="store_true",
                        help="accept a run that lacks gates (never one with a failure)")
    parser.add_argument("--allow-dirty", action="store_true")
    parser.add_argument("--allow-failures", action="store_true",
                        help="write the summary even with gated failures (diagnosis only)")
    parser.add_argument("--render", action="store_true", help="rewrite the README tables")
    parser.add_argument("--no-write", action="store_true", help="validate without writing any files")
    options = parser.parse_args()
    # default: the newest record; several records must be named (and share one build)
    newest = sorted(WORK.glob("run-*"))
    directories = options.run or ([newest[-1]] if newest else [])
    if not directories:
        raise SystemExit("no run_full.py record under " + str(WORK))
    provenance, gates, skipped, absent = merge(directories, options.allow_partial, options.allow_dirty)
    others = other_builds(options.other_build, provenance, options.allow_dirty)

    failed_gates, failed_cases = failures(gates)
    unit = (gates.get("unit") or {}).get("summary") or {}
    summary = {
        "provenance": provenance,
        "runs": provenance["runs"],
        "gates": {name: recorded(gate, ("command", "rc", "seconds", "loadavg", "commit", "run", "log",
                                        "report", "summary"))
                  for name, gate in sorted(gates.items())},
        "other_builds": [],
        "skipped_gates": skipped,
        "gates_not_run": absent,
        "unit_tests": ({key: unit.get(key) for key in
                        ("tests", "failures", "errors", "skipped", "golden", "mvn_rc")}
                       if "tests" in unit else None),
        "scale_timings": timings(gates.get("scale")),
        "pffull_timings": timings(gates.get("pffull")),
        "failed_gates": failed_gates,
        "failed_cases": failed_cases,
    }
    for other in others:
        entry = recorded(other, ("jar", "commits", "runs", "failed_gates", "failed_cases"))
        entry["gates"] = {name: recorded(gate, ("rc", "seconds", "commit", "run", "report", "summary"))
                          for name, gate in sorted(other["gates"].items())}
        summary["other_builds"].append(entry)
    summary["gated_failures"] = len(failed_gates) + sum(len(other["failed_gates"]) for other in others)
    shown = {key: summary[key] for key in ("failed_gates", "failed_cases", "gated_failures", "gates_not_run",
                                          "skipped_gates")}
    shown["runs"] = [Path(run["run"]).name for run in summary["runs"]]
    print(json.dumps(shown, indent=2))
    if summary["gated_failures"] and not options.allow_failures:
        # Nothing is written and the README is not rendered: a record with a failure
        # must not become the committed summary, however incomplete the run was allowed to be.
        print("refusing to write a summary with %d gated failure(s)" % summary["gated_failures"],
              file=sys.stderr)
        return 1
    text = None
    if options.render:
        text = README.read_text(encoding="utf-8")
        text = replace_block(text, "verification-table", verification_table(gates))
        text = replace_block(text, "verification-provenance", provenance_lines(provenance, gates, others))
        for name, marker, render in (("scale", "scale-table", lambda rows: timing_table(rows, "Job")),
                                     ("pffull", "mega-table", mega_table)):
            rows = summary[name + "_timings"]
            text = replace_block(text, marker, render(rows) if rows else
                                 ["No completed timing run for this build."])
    if not options.no_write:
        OUTPUT.write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8", newline="\n")
        if text is not None:
            README.write_text(text, encoding="utf-8", newline="\n")
            print("README tables rendered")
        print("SUMMARY " + OUTPUT.relative_to(ROOT).as_posix())
    return 1 if summary["gated_failures"] else 0


if __name__ == "__main__":
    sys.exit(main())
