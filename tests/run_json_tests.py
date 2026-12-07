#!/usr/bin/env python3
"""Run headless scenarios and optionally compare captured SINR baselines."""

import argparse
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import time


RECORD = re.compile(
    r"timeslot:\s*(\d+)\s+TX:(\d+)->RX:(\d+)\s+"
    r"power:\s*(\S+)\s+alpha:\s*(\S+)\s+"
    r"TX_placement:\s*\{\s*(-?\d+),\s*(-?\d+)\s*\}\s+"
    r"RX_placement:\s*\{\s*(-?\d+),\s*(-?\d+)\s*\}\s+"
    r"sinr:\s*(\S+)\s+dB\s*"
)
PRINTED_SETTING_TOLERANCE = 0.0051


def reject_constant(value):
    raise ValueError(f"Nonfinite JSON value: {value}")


def load_json(path):
    return json.loads(path.read_text(encoding="utf-8-sig"), parse_constant=reject_constant)


def baseline_input(text):
    """Read the original, unconverted configuration printed in captured stdout."""
    marker = re.search(r"^Input JSON \(before unit conversion\):[^\r\n]*[\r\n]+", text, re.MULTILINE)
    if marker is None:
        raise ValueError("Stdout does not contain the input JSON before unit conversion")
    data, _ = json.JSONDecoder(parse_constant=reject_constant).raw_decode(text[marker.end():].lstrip())
    if not isinstance(data, dict):
        raise ValueError("Captured input JSON must be an object")
    return data


def physical_config(data):
    """Ignore rendering controls and panel admission metadata, not RF settings."""
    ignored = {"plot", "gui", "antenna_count_limit", "base_station_antenna_counts_limit"}
    physical = {key: value for key, value in data.items() if key not in ignored}
    if physical.get("timeslot", 0) == 0:
        physical.pop("timeslot", None)
    tx, rx = data.get("base_stations", 0), data.get("mobile_stations", 0)
    if tx > 0 and physical.get("timeslots") == (rx + tx - 1) // tx:
        physical.pop("timeslots", None)
    return physical


def check_input_matches(captured, fixture):
    expected, actual = physical_config(fixture), physical_config(captured)
    changed = sorted(key for key in expected.keys() | actual.keys()
                     if expected.get(key) != actual.get(key))
    if changed:
        raise ValueError("Captured input differs from the test configuration: " + ", ".join(changed))


def parse_records(text, data):
    """Validate and key scheduled links by internal (timeslot, transmitter) IDs."""
    tx, rx = data["base_stations"], data["mobile_stations"]
    if any(type(count) is not int or count <= 0 for count in (tx, rx)):
        raise ValueError("Station counts must be positive integers")
    slots = (rx + tx - 1) // tx
    if data.get("timeslots", slots) != slots:
        raise ValueError("Explicit timeslots disagrees with the station counts")
    tables = [data[key] for key in ("base_to_mobile_station_id_selection_lut",
                                   "base_station_power_dBm_lut", "base_station_scan_alpha_deg_lut")]
    if any(len(table) != slots or any(len(row) != tx for row in table) for table in tables):
        raise ValueError("Schedule dimensions disagree with station counts")
    bindings, powers, angles = tables
    if len(data["base_station_location"]) != tx or len(data["mobile_station_location"]) != rx:
        raise ValueError("Location counts disagree with station counts")
    if any(len(set(row)) != tx or any(type(client) is not int or not 1 <= client <= rx for client in row)
           for row in bindings):
        raise ValueError("Bindings must use distinct, valid client IDs within each slot")
    if {client for row in bindings for client in row} != set(range(1, rx + 1)):
        raise ValueError("Binding schedule does not cover every client")

    records = {}
    for line in text.splitlines():
        line = line.strip()
        if not line.startswith("timeslot:"):
            continue
        match = RECORD.fullmatch(line)
        if match is None:
            raise ValueError("Malformed scheduled stdout record: " + line)
        slot, transmitter, client = map(int, match.groups()[:3])
        power, alpha = map(float, match.groups()[3:5])
        x, y, client_x, client_y = map(int, match.groups()[5:9])
        sinr = float(match.group(10))
        key = (slot, transmitter)
        if key in records or not (0 <= slot < slots and 0 <= transmitter < tx):
            raise ValueError(f"Duplicate or unexpected scheduled link: {key}")
        if client != bindings[slot][transmitter] - 1:
            raise ValueError(f"Client differs from the scheduled binding: {key}")
        if [x, y] != data["base_station_location"][transmitter] or [client_x, client_y] != data["mobile_station_location"][client]:
            raise ValueError(f"Station coordinates differ from the input: {key}")
        expected_power, expected_alpha = powers[slot][transmitter], angles[slot][transmitter]
        if not all(math.isfinite(value) for value in (power, alpha, sinr, expected_power, expected_alpha)):
            raise ValueError(f"Nonfinite scheduled value: {key}")
        if abs(power - expected_power) > PRINTED_SETTING_TOLERANCE or abs(alpha - expected_alpha) > PRINTED_SETTING_TOLERANCE:
            raise ValueError(f"Power or scan angle differs from the input: {key}")
        records[key] = {"rx_id": client, "power_dbm": power, "alpha_deg": alpha,
                        "tx_position": (x, y), "rx_position": (client_x, client_y), "sinr_db": sinr}
    if set(records) != {(slot, transmitter) for slot in range(slots) for transmitter in range(tx)}:
        raise ValueError("Stdout does not contain every scheduled link exactly once")
    return records


def compare_records(actual, expected, tolerance):
    if not math.isfinite(tolerance) or tolerance < 0:
        raise ValueError("SINR tolerance must be finite and nonnegative")
    if not actual or actual.keys() != expected.keys():
        raise ValueError("Actual and baseline scheduled link sets differ")
    deltas = {key: abs(actual[key]["sinr_db"] - expected[key]["sinr_db"]) for key in expected}
    mismatches = [key for key, delta in deltas.items() if not math.isfinite(delta) or delta > tolerance + 1e-9]
    if mismatches:
        key = mismatches[0]
        raise ValueError(f"SINR differs in {len(mismatches)} link(s); slot/TX {key}: "
                         f"expected {expected[key]['sinr_db']:.2f}, got {actual[key]['sinr_db']:.2f} dB "
                         f"(tolerance {tolerance:g} dB)")
    return {"max_abs_sinr_delta_db": max(deltas.values()), "compared_links": len(expected)}


def summarize_records(records, data):
    target = data["sinr_limit_dB"]
    if not math.isfinite(target):
        raise ValueError("SINR target must be finite")
    clients = {}
    for row in records.values():
        client = row["rx_id"]
        clients[client] = min(clients.get(client, math.inf), row["sinr_db"])
    return {"min_sinr_db": min(row["sinr_db"] for row in records.values()), "target_db": target,
            "links_meeting_target": sum(row["sinr_db"] >= target for row in records.values()),
            "scheduled_links": len(records), "clients_meeting_target": sum(value >= target for value in clients.values()),
            "client_count": data["mobile_stations"]}


def run_fixture(fixture, args, root):
    result = {"scenario": fixture.name, "status": "error", "returncode": None}
    case_output = args.output_dir / fixture.stem
    started = time.monotonic()
    try:
        baseline = None
        if args.compare_baselines:
            matches = sorted(args.baselines_dir.glob(f"*/{fixture.stem}_out.log"))
            if not matches:
                result.update(status="skipped", reason="No numerical baseline")
                return result
            if len(matches) != 1:
                raise ValueError("Multiple baseline stdout files match this scenario")
            baseline = matches[0]
            result["baseline"] = str(baseline)

        data = load_json(fixture)
        expected_records = None
        if baseline is not None:
            expected_stdout = baseline.read_text(encoding="utf-8-sig")
            check_input_matches(baseline_input(expected_stdout), data)
            expected_records = parse_records(expected_stdout, data)

        case_output.mkdir(parents=True, exist_ok=True)
        # JSON mode owns render controls, so pass the headless copy to the executable.
        evaluation = dict(data, plot=False, gui=False)
        input_file = case_output / "input.json"
        input_file.write_text(json.dumps(evaluation, indent=2, allow_nan=False) + "\n", encoding="utf-8")
        if (root / "font").is_dir():
            shutil.copytree(root / "font", case_output / "font", dirs_exist_ok=True)
        command = [str(args.executable), "--file", str(input_file), "--output_dir", str(case_output)]
        result["command"] = command
        with (case_output / "stdout.log").open("wb") as stdout, (case_output / "stderr.log").open("wb") as stderr:
            process = subprocess.Popen(command, cwd=case_output, stdout=stdout, stderr=stderr)
            try:
                result["returncode"] = process.wait(timeout=args.timeout)
            except subprocess.TimeoutExpired:
                process.kill()
                process.wait()
                result.update(status="timeout", error=f"Exceeded {args.timeout} seconds")
                return result
        if result["returncode"] != 0:
            result.update(status="failed", error=f"Executable exit code {result['returncode']}")
            return result

        stdout_text = (case_output / "stdout.log").read_text(encoding="utf-8-sig")
        check_input_matches(baseline_input(stdout_text), evaluation)
        records = parse_records(stdout_text, data)
        result.update(summarize_records(records, data))
        result["target_met"] = result["links_meeting_target"] == result["scheduled_links"]
        if expected_records is not None:
            result["regression_passed"] = False
            try:
                result.update(compare_records(records, expected_records, args.sinr_tolerance))
            except ValueError as error:
                result.update(status="failed", error=str(error))
                return result
            result["regression_passed"] = True
        if args.require_target and not result["target_met"]:
            result.update(status="failed", error="Not every scheduled link meets the JSON SINR target")
            return result
        result["status"] = "passed"
    except (OSError, ValueError, TypeError, AttributeError, KeyError, IndexError) as error:
        result["error"] = str(error)
    finally:
        result["duration_seconds"] = round(time.monotonic() - started, 3)
        if result["status"] != "skipped":
            case_output.mkdir(parents=True, exist_ok=True)
            (case_output / "result.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    return result


def write_summary(results, args):
    failed = sum(result["status"] not in ("passed", "skipped") for result in results)
    skipped = sum(result["status"] == "skipped" for result in results)
    executed = len(results) - skipped
    (args.output_dir / "summary.json").write_text(json.dumps(results, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    lines = ["## JSON scenario results", "", f"Cases: {len(results)}; selected: {executed}; skipped: {skipped}; failures: {failed}.",
             "", "| Scenario | Result | Minimum SINR (dB) | Clients meeting target |", "|---|---|---:|---:|"]
    for result in results:
        minimum = f"{result['min_sinr_db']:.2f}" if "min_sinr_db" in result else "—"
        coverage = f"{result['clients_meeting_target']}/{result['client_count']}" if "client_count" in result else "—"
        lines.append(f"| {result['scenario']} | {result['status']} | {minimum} | {coverage} |")
    if not args.require_target:
        lines.extend(["", "SINR target coverage is reported separately; it is not a quality gate."])
    text = "\n".join(lines) + "\n"
    (args.output_dir / "summary.md").write_text(text, encoding="utf-8")
    if os.environ.get("GITHUB_STEP_SUMMARY"):
        with open(os.environ["GITHUB_STEP_SUMMARY"], "a", encoding="utf-8") as stream:
            stream.write(text)
    if not executed:
        print("::error::No scenarios were selected; refusing an empty numerical pass.")
    elif failed:
        print(f"::error::{failed}/{executed} selected scenarios failed; see test artifacts.")
    return 1 if failed or not executed else 0


def main(argv=None):
    root = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--executable", type=Path, required=True)
    parser.add_argument("--tests-dir", type=Path, default=root / "tests")
    parser.add_argument("--output-dir", type=Path, default=root / "build/test-results")
    parser.add_argument("--timeout", type=int, default=300, help="Seconds per JSON case")
    parser.add_argument("--compare-baselines", action="store_true", help="Run only scenarios with matching baseline stdout and compare every scheduled SINR")
    parser.add_argument("--baselines-dir", type=Path, default=root / "tests/baselines")
    parser.add_argument("--sinr-tolerance", type=float, default=0.01, help="Absolute tolerance in dB for printed SINR (default: one printed step)")
    parser.add_argument("--require-target", action="store_true", help="Also require every link to meet the JSON SINR target")
    args = parser.parse_args(argv)
    args.executable = args.executable.resolve()
    args.tests_dir = args.tests_dir.resolve()
    args.output_dir = args.output_dir.resolve()
    args.baselines_dir = args.baselines_dir.resolve()
    if not args.executable.is_file():
        parser.error(f"Executable not found: {args.executable}")
    if args.timeout <= 0:
        parser.error("--timeout must be positive")
    if not math.isfinite(args.sinr_tolerance) or args.sinr_tolerance < 0:
        parser.error("--sinr-tolerance must be finite and nonnegative")
    fixtures = sorted(args.tests_dir.glob("*.json"))
    if not fixtures:
        parser.error(f"No JSON scenarios found in {args.tests_dir}")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    results = []
    for fixture in fixtures:
        result = run_fixture(fixture, args, root)
        results.append(result)
        detail = result.get("error", result.get("reason", f"exit {result['returncode']}"))
        print(f"{result['status'].upper()}: {fixture.name} ({detail})", flush=True)
    return write_summary(results, args)


if __name__ == "__main__":
    raise SystemExit(main())
