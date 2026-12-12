#!/usr/bin/env python3
#
# SPDX-License-Identifier: GPL-3.0-or-later
# This file is part of the trimAl Java port verification tooling
# (https://github.com/inab/trimal, GPL-3.0-or-later).
#

"""The integrated JUnit suites of the working tree as one gate, the golden CLI gate included.

    python3 verify/run_unit.py             # -> verify/work/unit-<timestamp>/report.json

Compiles the sources of the tree and runs surefire through the Maven wrapper (`mvn test`,
which leaves the JAR under verification alone). The counts are read from surefire's own
XML, written afresh: the previous reports are removed first, so a count can never come
from an earlier build. One test of trimal.GoldenCliTest checks the stream redirection
seam; the others are recorded reference cases, counted apart.
"""
import json
import os
from pathlib import Path
import subprocess
import sys
import time
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[1]
WORK = ROOT / "verify" / "work"
REPORTS = ROOT / "java" / "target" / "surefire-reports"
sys.path.insert(0, str(ROOT / "verify"))

import toolchain  # noqa: E402


def surefire_counts():
    """Totals over the test classes surefire ran, and the golden class on its own."""
    tests = {"tests": 0, "failures": 0, "errors": 0, "skipped": 0, "classes": 0, "golden": None}
    for path in sorted(REPORTS.glob("TEST-*.xml")):
        element = ET.parse(path).getroot()
        counts = {key: int(element.attrib.get(key, 0)) for key in ("tests", "failures", "errors", "skipped")}
        tests["classes"] += 1
        for key in counts:
            tests[key] += counts[key]
        if element.attrib.get("name") == "trimal.GoldenCliTest":
            tests["golden"] = {"cases": counts["tests"] - 1,
                               "failed": counts["failures"] + counts["errors"]}
    return tests


def main():
    # The wrapper takes the JDK from JAVA_HOME, or from the java the runners use.
    environment = dict(os.environ)
    java = toolchain.java_tool("java")
    if not environment.get("JAVA_HOME"):
        # the JDK directory is the parent of the bin/ that holds the java on PATH
        environment["JAVA_HOME"] = str(Path(java).resolve().parent.parent)
    for stale in REPORTS.glob("TEST-*.xml"):
        stale.unlink()

    # Two runs started in the same second must not share a directory.
    out, serial = None, 0
    while True:
        out = WORK / ("unit-" + time.strftime("%Y%m%d-%H%M%S") + ("" if not serial else "-%d" % serial))
        try:
            out.mkdir(parents=True)
            break
        except FileExistsError:
            serial += 1
    with open(out / "mvn.log", "wb") as log:
        code = subprocess.call(["bash", str(ROOT / "java" / "mvnw"), "-B", "-f", "java/pom.xml", "test"],
                               cwd=ROOT, env=environment, stdin=subprocess.DEVNULL,
                               stdout=log, stderr=subprocess.STDOUT)
    counts = surefire_counts()
    version = subprocess.run([java, "-version"], capture_output=True, text=True).stderr.splitlines()[:1]
    failed = counts["failures"] + counts["errors"]
    complete = counts["tests"] > 0 and counts["golden"] is not None
    report = {"mvn_rc": code, "java": version, "log": (out / "mvn.log").relative_to(ROOT).as_posix(),
              "summary": dict(counts, mvn_rc=code)}
    (out / "report.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8", newline="\n")
    print("TESTS %d in %d class(es), %d failed, %d error(s); golden CLI %s" % (
        counts["tests"], counts["classes"], counts["failures"], counts["errors"], counts["golden"]))
    print("REPORT " + (out / "report.json").relative_to(ROOT).as_posix())
    return 0 if code == 0 and not failed and complete else 1


if __name__ == "__main__":
    sys.exit(main())
