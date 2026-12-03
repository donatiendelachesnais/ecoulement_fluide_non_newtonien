"""Run a FreeFem++ input file and export its iteration log to CSV."""

from __future__ import annotations

import argparse
import csv
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path


NUMBER = r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?|[+-]?(?:nan|inf(?:inity)?)"
CONTINUATION_PATTERN = re.compile(
    rf"Continuation\s*:\s*n\s*=\s*({NUMBER})", re.IGNORECASE
)
ITERATION_PATTERN = re.compile(
    r"^\s*(Newton\s+iteration|Iteration)\s+(\d+)\s*:\s*(.*)$",
    re.IGNORECASE,
)
METRIC_PATTERN = re.compile(
    rf"(?P<name>errH|errW|errT|errMu|n|alpha)\s*=\s*(?P<value>{NUMBER})",
    re.IGNORECASE,
)
OLD_NEWTON_METRIC_PATTERN = re.compile(
    rf"\|\|h\|\|\s*=\s*(?P<value>{NUMBER})", re.IGNORECASE
)
METADATA_LINE_PATTERN = re.compile(
    rf"^\s*,?\s*(?P<name>n|alpha)\s*=\s*(?P<value>{NUMBER})\s*$",
    re.IGNORECASE,
)
LU_PIVOT_ERROR_PATTERN = re.compile(
    r"MATERROR\s+3\s*:\s*LU\s+SkyLine\s+pivot", re.IGNORECASE
)
EDP_LINE_PATTERN = re.compile(r"current\s+line\s*=\s*(\d+)", re.IGNORECASE)


def find_freefem(executable: str | None) -> str:
    if executable:
        candidate = Path(executable).expanduser()
        if candidate.is_file():
            return str(candidate.resolve())
        found = shutil.which(executable)
        if found:
            return found
        raise FileNotFoundError(
            f"FreeFem++ executable not found: {executable!r}. "
            "Pass its path with --freefem."
        )

    for name in ("FreeFem++", "FreeFem++-nw"):
        found = shutil.which(name)
        if found:
            return found

    if os.name == "nt":
        program_files = Path(os.environ.get("ProgramFiles(x86)", r"C:\Program Files (x86)"))
        candidate = program_files / "FreeFem++" / "FreeFem++.exe"
        if candidate.is_file():
            return str(candidate)

    raise FileNotFoundError(
        "FreeFem++ was not found on PATH. Pass its path with --freefem."
    )


def parse_iteration_log(output: str) -> list[dict[str, int | float | str]]:
    rows: list[dict[str, int | float | str]] = []
    stage = -1
    current_n: float | str = ""
    previous_n: float | None = None
    lines = output.splitlines()

    for line in lines:
        continuation = CONTINUATION_PATTERN.search(line)
        if continuation:
            n_value = float(continuation.group(1))
            current_n = n_value
            stage = 0 if previous_n is None or n_value >= previous_n else stage + 1
            previous_n = n_value
            continue

        iteration = ITERATION_PATTERN.match(line)
        if not iteration:
            metadata = METADATA_LINE_PATTERN.match(line)
            if metadata and rows:
                name = metadata.group("name").lower()
                value = float(metadata.group("value"))
                if name == "n":
                    stage = (
                        0
                        if previous_n is None or value >= previous_n
                        else stage + 1
                    )
                    current_n = value
                    previous_n = value
                    rows[-1]["n"] = value
                    rows[-1]["stage"] = stage
                else:
                    rows[-1]["alpha"] = value
            continue

        metrics = {
            match.group("name").lower(): float(match.group("value"))
            for match in METRIC_PATTERN.finditer(iteration.group(3))
        }
        old_newton = OLD_NEWTON_METRIC_PATTERN.search(iteration.group(3))
        if old_newton:
            metrics["errh"] = float(old_newton.group("value"))

        if "n" in metrics:
            n_value = metrics["n"]
            stage = 0 if previous_n is None or n_value >= previous_n else stage + 1
            current_n = n_value
            previous_n = n_value

        method = (
            "Newton"
            if "errh" in metrics
            else "CoupledFixedPoint"
            if "errt" in metrics
            else "FixedPoint"
        )
        rows.append(
            {
                "method": method,
                "stage": stage,
                "n": metrics.get("n", current_n),
                "alpha": metrics.get("alpha", ""),
                "iteration": int(iteration.group(2)),
                "errH": metrics.get("errh", ""),
                "errW": metrics.get("errw", ""),
                "errT": metrics.get("errt", ""),
                "errMu": metrics.get("errmu", ""),
            }
        )

    return rows


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Run a FreeFem++ .edp file and save its iteration log as CSV."
    )
    default_edp = Path(__file__).with_name("methode_newton.edp")
    parser.add_argument(
        "--edp",
        type=Path,
        default=default_edp,
        help="FreeFem++ input file (default: methode_newton.edp beside this script)",
    )
    parser.add_argument(
        "--csv",
        type=Path,
        help="CSV output path (default: iteration_history.csv beside the .edp file)",
    )
    parser.add_argument(
        "--freefem",
        help="FreeFem++ executable path (default: search PATH and standard Windows location)",
    )
    parser.add_argument(
        "--log",
        type=Path,
        help="Optional path for saving the complete FreeFem++ console output",
    )
    args = parser.parse_args()

    edp_path = args.edp.expanduser().resolve()
    if not edp_path.is_file():
        parser.error(f"FreeFem++ input file does not exist: {edp_path}")

    try:
        executable = find_freefem(args.freefem)
    except FileNotFoundError as error:
        parser.error(str(error))

    csv_path = (
        args.csv.expanduser().resolve()
        if args.csv
        else edp_path.with_name("iteration_history.csv")
    )
    command = [executable, "-nw", "-v", "0", edp_path.name]
    result = subprocess.run(
        command,
        cwd=edp_path.parent,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        encoding="utf-8",
        errors="replace",
        check=False,
    )

    rows = parse_iteration_log(result.stdout)
    handled_pivot_failure = (
        result.returncode != 0
        and LU_PIVOT_ERROR_PATTERN.search(result.stdout) is not None
    )
    failure_notice = ""
    if handled_pivot_failure:
        edp_line = EDP_LINE_PATTERN.search(result.stdout)
        line_info = f", EDP line {edp_line.group(1)}" if edp_line else ""
        failure_notice = (
            "INFO: FreeFem++ stopped on MATERROR 3 "
            f"(LU SkyLine pivot{line_info}; exit code {result.returncode}). "
            f"{len(rows)} partial iteration(s) parsed."
        )

    if rows or handled_pivot_failure:
        with csv_path.open("w", newline="", encoding="utf-8") as csv_file:
            writer = csv.DictWriter(
                csv_file,
                fieldnames=(
                    "method",
                    "stage",
                    "n",
                    "alpha",
                    "iteration",
                    "errH",
                    "errW",
                    "errT",
                    "errMu",
                ),
            )
            writer.writeheader()
            writer.writerows(rows)

        if rows:
            print(f"Saved {len(rows)} iteration records to {csv_path}")
        elif handled_pivot_failure:
            print(f"Saved an empty iteration CSV to {csv_path}")

    if args.log:
        log_path = args.log.expanduser().resolve()
        log_contents = result.stdout
        if failure_notice:
            log_contents += f"\n\n{failure_notice}\n"
        log_path.write_text(log_contents, encoding="utf-8")

    if args.log:
        print(f"Saved console output to {args.log.expanduser().resolve()}")

    if result.returncode != 0:
        if handled_pivot_failure:
            print(failure_notice)
            return 0

        tail = "\n".join(result.stdout.splitlines()[-20:])
        if tail:
            sys.stderr.write(f"\n{tail}\n")
        print(
            f"FreeFem++ exited with status {result.returncode}.",
            file=sys.stderr,
        )
        return result.returncode

    if not rows:
        sys.stderr.write(result.stdout)
        print(
            "No recognized iteration records were found in the FreeFem++ output.",
            file=sys.stderr,
        )
        return 1

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
