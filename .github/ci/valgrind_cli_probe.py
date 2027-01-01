"""Run two knitr-only controls outside the package scan, using its installed library."""

import json
import os
from pathlib import Path
import re
import subprocess
import sys

# This is the complete executable chunk from the affected Advanced vignette.
PROBE = """
stopifnot(!"colocboost" %in% loadedNamespaces(), !"cli" %in% loadedNamespaces())
knitr::opts_chunk$set(collapse = TRUE, comment = "#>", dpi = 70)
stopifnot(!"colocboost" %in% loadedNamespaces(), "cli" %in% loadedNamespaces())
for (name in c("knitr", "cli")) {
  stopifnot(normalizePath(dirname(find.package(name))) == normalizePath(Sys.getenv("R_LIBS_USER")))
  cat(name, as.character(packageVersion(name)), find.package(name), "\\n")
}
cat("CONTROL_OK", Sys.getenv("CLI_NO_THREAD", "default"), "\\n")
"""


def classify(text, status, *, disabled):
    """Recognize only the recorded TLS context in the default control, never in package logs."""
    errors = re.findall(r"ERROR SUMMARY:\s*([0-9,]+) errors from ([0-9,]+) contexts", text)
    if re.search(r"Invalid (read|write|free)|uninitialised|(?:definitely|indirectly) lost:\s*[1-9]", text, re.I):
        return "failed"
    possible = re.findall(r"possibly lost:\s*([1-9][0-9,]*) bytes in ([0-9,]+) blocks?", text)
    if status == 0 and errors == [("0", "0")] and not possible:
        return "clean"
    if (not disabled and status == 97 and errors == [("1", "1")] and possible == [("352", "1")]
            and re.search(r"352 bytes in 1 blocks? are possibly lost.*?allocate_dtv.*?_dl_allocate_tls"
                          r".*?pthread_create.*?cli__start_thread.*?clic_start_thread", text, re.S)):
        return "cli-thread"
    return "failed"


def main(r, library, output):
    directory = Path(output)
    directory.mkdir(parents=True)
    results = {}
    for mode in ("default", "disabled"):
        env = dict(os.environ, R_LIBS_USER=library, R_PROFILE_USER=os.devnull, R_ENVIRON_USER=os.devnull)
        env.pop("CLI_NO_THREAD", None)
        if mode == "disabled":
            env["CLI_NO_THREAD"] = "1"
        cmd = [r, "-d", "valgrind",
               "--debugger-args=--leak-check=full --show-leak-kinds=definite,possible "
               "--errors-for-leak-kinds=definite,possible --error-exitcode=97",
               "--vanilla", "--no-echo"]
        log = directory / (mode + ".log")
        with log.open("xb") as stream:
            run = subprocess.run(cmd, input=PROBE.encode(), env=env, cwd=directory,
                                 stdout=stream, stderr=subprocess.STDOUT, timeout=150)
        text = log.read_text(errors="replace")
        outcome = classify(text, run.returncode, disabled=mode == "disabled")
        if "CONTROL_OK " + env.get("CLI_NO_THREAD", "default") not in text:
            outcome = "failed"
        results[mode] = {"status": outcome, "exit_code": run.returncode}
        print(f"knitr only, cli timer {mode}: {outcome} (exit {run.returncode})")
    (directory / "controls.json").write_text(json.dumps(results, indent=2) + "\n")
    return int(any(row["status"] == "failed" for row in results.values()))


if __name__ == "__main__":
    sys.exit(main(*sys.argv[1:]))
