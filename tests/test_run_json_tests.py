"""Exercise regression validation without launching the executable."""

import contextlib
import copy
import importlib.util
import io
import json
from pathlib import Path
import tempfile
import unittest
from unittest import mock


SPEC = importlib.util.spec_from_file_location(
    "json_test_runner", Path(__file__).with_name("run_json_tests.py")
)
runner = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(runner)


def scenario():
    return {
        "timeslot": 0,
        "plot": True,
        "gui": True,
        "frequency": 3820000000,
        "bandwidth": 20000000,
        "base_stations": 2,
        "mobile_stations": 3,
        "sinr_limit_dB": 20,
        "antenna_count_limit": [4, 4],
        "base_station_antenna_counts": [2, 2],
        "base_station_location": [[0, 0], [100, 0]],
        "mobile_station_location": [[10, 20], [30, 40], [50, 60]],
        "base_station_power_dBm_lut": [[10, 11], [11, 10]],
        "base_station_scan_alpha_deg_lut": [
            [1.234567, -3.454321],
            [5.678901, -7.891011],
        ],
        "base_to_mobile_station_id_selection_lut": [[1, 2], [3, 1]],
    }


def records_text(data, sinrs=(20.0, 21.0, 22.0, 23.0)):
    lines = []
    for slot, bindings in enumerate(data["base_to_mobile_station_id_selection_lut"]):
        for tx, client in enumerate(bindings):
            rx = client - 1
            x, y = data["base_station_location"][tx]
            rx_x, rx_y = data["mobile_station_location"][rx]
            power = data["base_station_power_dBm_lut"][slot][tx]
            alpha = data["base_station_scan_alpha_deg_lut"][slot][tx]
            lines.append(
                f"timeslot: {slot}\tTX:{tx}->RX:{rx}\t"
                f"power: {power:.2f}\talpha: {alpha:.2f}\t"
                f"TX_placement: {{ {x},{y} }}\t"
                f"RX_placement: {{ {rx_x},{rx_y} }}\t"
                f"sinr: {sinrs[len(lines)]:.2f} dB"
            )
    return "\n".join(lines) + "\n"


def baseline_text(data, sinrs=(20.0, 21.0, 22.0, 23.0)):
    return (
        "PID: 1234\n"
        "Input JSON (before unit conversion): C:\\measurements\\input.json\n"
        + json.dumps(data, ensure_ascii=False, indent=2)
        + "\n[info] Initializing simulator\n"
        + records_text(data, sinrs)
    )


class BaselineInputTests(unittest.TestCase):
    def test_extracts_json_among_dynamic_log_messages(self):
        data = scenario()
        data["description"] = "Référence"
        self.assertEqual(runner.baseline_input(baseline_text(data)), data)

    def test_missing_or_truncated_input_is_rejected(self):
        for text in ("timeslot: 0 TX:0->RX:0", "Input JSON (before unit conversion): x\n{"):
            with self.subTest(text=text), self.assertRaises(ValueError):
                runner.baseline_input(text)

    def test_controls_caps_and_derived_defaults_are_not_physical_changes(self):
        expected = scenario()
        actual = copy.deepcopy(expected)
        actual.update(plot=False, gui=False, antenna_count_limit=[512, 512])
        actual.pop("timeslot")
        actual["timeslots"] = 2
        self.assertEqual(runner.physical_config(actual), runner.physical_config(expected))

    def test_changed_carrier_bandwidth_or_schedule_is_stale(self):
        expected = scenario()
        changes = {"frequency": 3700000000, "bandwidth": 80000000,
                   "base_station_power_dBm_lut": [[9, 11], [10, 10]]}
        for key, value in changes.items():
            with self.subTest(key=key):
                actual = copy.deepcopy(expected)
                actual[key] = value
                self.assertNotEqual(runner.physical_config(actual), runner.physical_config(expected))

    def test_nondefault_timeslot_and_wrong_timeslots_remain_detectable(self):
        expected = scenario()
        for key, value in (("timeslot", 1), ("timeslots", 7)):
            with self.subTest(key=key):
                actual = copy.deepcopy(expected)
                actual[key] = value
                self.assertNotEqual(runner.physical_config(actual), runner.physical_config(expected))


class ScheduledRecordTests(unittest.TestCase):
    def setUp(self):
        self.data = scenario()
        self.text = records_text(self.data)

    def test_output_order_does_not_change_binding_identity(self):
        ordered = runner.parse_records(self.text, self.data)
        reversed_text = "noise before records\n" + "\n".join(reversed(self.text.splitlines()))
        self.assertEqual(runner.parse_records(reversed_text, self.data), ordered)
        self.assertEqual(set(ordered), {(0, 0), (0, 1), (1, 0), (1, 1)})
        self.assertEqual(ordered[(1, 0)]["rx_id"], 2)

    def test_missing_duplicate_or_unexpected_record_is_rejected(self):
        lines = self.text.splitlines()
        examples = ["\n".join(lines[:-1]), self.text + lines[0],
                    self.text.replace("timeslot: 0", "timeslot: 2", 1), ""]
        for text in examples:
            with self.subTest(text=text), self.assertRaises(ValueError):
                runner.parse_records(text, self.data)

    def test_wrong_binding_position_or_printed_rf_value_is_rejected(self):
        replacements = [("TX:0->RX:0", "TX:0->RX:1"),
                        ("TX_placement: { 0,0 }", "TX_placement: { 1,0 }"),
                        ("RX_placement: { 10,20 }", "RX_placement: { 10,21 }"),
                        ("power: 10.00", "power: 10.02"),
                        ("alpha: 1.23", "alpha: 1.24")]
        for before, after in replacements:
            with self.subTest(field=before), self.assertRaises(ValueError):
                runner.parse_records(self.text.replace(before, after, 1), self.data)

    def test_malformed_and_nonfinite_records_are_rejected(self):
        replacements = [("sinr: 20.00", "sinr: nan"),
                        ("sinr: 20.00", "sinr: inf"),
                        ("power: 10.00", "power: nan"),
                        ("alpha: 1.23", "alpha: inf"),
                        ("TX:0->RX:0", "TX:broken")]
        for before, after in replacements:
            with self.subTest(field=after), self.assertRaises(ValueError):
                runner.parse_records(self.text.replace(before, after, 1), self.data)

    def test_complete_coverage_allows_a_client_repeated_in_another_slot(self):
        parsed = runner.parse_records(self.text, self.data)
        self.assertEqual(parsed[(0, 0)]["rx_id"], parsed[(1, 1)]["rx_id"])
        self.assertEqual(len(parsed), 4)

    def test_simultaneous_duplicate_clients_and_missing_coverage_are_rejected(self):
        schedules = [[[1, 1], [3, 2]], [[1, 2], [1, 2]]]
        for bindings in schedules:
            data = copy.deepcopy(self.data)
            data["base_to_mobile_station_id_selection_lut"] = bindings
            with self.subTest(bindings=bindings), self.assertRaises(ValueError):
                runner.parse_records(records_text(data), data)

    def test_bad_table_dimensions_and_explicit_timeslots_are_rejected(self):
        for key, value in (("base_station_power_dBm_lut", [[10], [11, 10]]),
                           ("base_station_scan_alpha_deg_lut", [[1, 2]]),
                           ("timeslots", 9)):
            data = copy.deepcopy(self.data)
            data[key] = value
            with self.subTest(key=key), self.assertRaises(ValueError):
                runner.parse_records(self.text, data)

    def test_a_finite_target_deficit_is_reported_instead_of_rejected_by_parser(self):
        text = records_text(self.data, (-5.0, 21.0, 22.0, 23.0))
        parsed = runner.parse_records(text, self.data)
        summary = runner.summarize_records(parsed, self.data)
        self.assertEqual(summary["min_sinr_db"], -5.0)
        self.assertEqual(summary["links_meeting_target"], 3)
        self.assertEqual(summary["clients_meeting_target"], 2)


class RegressionComparisonTests(unittest.TestCase):
    def setUp(self):
        self.data = scenario()
        self.expected = runner.parse_records(records_text(self.data), self.data)

    def test_one_printed_step_is_within_default_tolerance(self):
        actual = copy.deepcopy(self.expected)
        actual[(0, 0)]["sinr_db"] += 0.01
        summary = runner.compare_records(actual, self.expected, 0.01)
        self.assertEqual(summary["compared_links"], 4)
        self.assertAlmostEqual(summary["max_abs_sinr_delta_db"], 0.01)

    def test_regression_outside_tolerance_is_rejected(self):
        actual = copy.deepcopy(self.expected)
        actual[(0, 0)]["sinr_db"] -= 0.02
        with self.assertRaises(ValueError):
            runner.compare_records(actual, self.expected, 0.01)

    def test_comparison_requires_identical_binding_keys(self):
        actual = copy.deepcopy(self.expected)
        actual.pop((1, 0))
        with self.assertRaises(ValueError):
            runner.compare_records(actual, self.expected, 0.01)


class RunnerIntegrationTests(unittest.TestCase):
    def run_suite(self, fixture_data=None, baseline_data=None, actual_sinrs=None,
                  extra_args=(), include_baseline=True, duplicate_baseline=False,
                  add_unbaselined=False):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        root = Path(temporary.name)
        fixtures = root / "fixtures"
        fixtures.mkdir()
        baseline_dir = root / "baselines" / "example"
        baseline_dir.mkdir(parents=True)
        output = root / "output"
        executable = root / "fake-executable"
        executable.write_bytes(b"")
        data = fixture_data or scenario()
        original = json.dumps(data, ensure_ascii=False, indent=2).encode("utf-8")
        fixture = fixtures / "example.json"
        fixture.write_bytes(original)
        if add_unbaselined:
            (fixtures / "future.json").write_bytes(original)
        if include_baseline:
            golden = baseline_text(baseline_data or data)
            (baseline_dir / "example_out.log").write_text(golden, encoding="utf-8")
            if duplicate_baseline:
                other = root / "baselines" / "duplicate"
                other.mkdir()
                (other / "example_out.log").write_text(golden, encoding="utf-8")

        captures = []

        def fake_popen(command, cwd, stdout, stderr):
            path = Path(command[command.index("--file") + 1])
            run_input = json.loads(path.read_text(encoding="utf-8"))
            captures.append((path, run_input))
            text = baseline_text(run_input, actual_sinrs or (20.0, 21.0, 22.0, 23.0))
            try:
                stdout.write(text)
            except TypeError:
                stdout.write(text.encode("utf-8"))
            process = mock.Mock()
            process.wait.return_value = 0
            return process

        arguments = ["run_json_tests.py", "--executable", str(executable),
                     "--tests-dir", str(fixtures), "--output-dir", str(output),
                     "--compare-baselines", "--baselines-dir", str(root / "baselines"),
                     *extra_args]
        with mock.patch("sys.argv", arguments), \
                mock.patch.object(runner.subprocess, "Popen", side_effect=fake_popen) as process, \
                contextlib.redirect_stdout(io.StringIO()):
            code = runner.main()
        self.assertEqual(fixture.read_bytes(), original)
        return code, process, captures, json.loads((output / "summary.json").read_text())

    def test_runs_headless_copy_and_reports_unbaselined_fixture_as_skipped(self):
        code, process, captures, results = self.run_suite(add_unbaselined=True)
        self.assertEqual(code, 0)
        self.assertEqual(process.call_count, 1)
        self.assertEqual(captures[0][0].name, "input.json")
        self.assertFalse(captures[0][1]["plot"])
        self.assertFalse(captures[0][1]["gui"])
        self.assertEqual({r["status"] for r in results}, {"passed", "skipped"})

    def test_stale_input_is_rejected_before_execution(self):
        baseline = scenario()
        baseline["frequency"] = 3700000000
        code, process, _, results = self.run_suite(baseline_data=baseline)
        self.assertNotEqual(code, 0)
        process.assert_not_called()
        self.assertNotEqual(results[0]["status"], "passed")

    def test_missing_all_baselines_cannot_be_an_empty_pass(self):
        code, process, _, _ = self.run_suite(include_baseline=False)
        self.assertNotEqual(code, 0)
        process.assert_not_called()

    def test_duplicate_baselines_are_rejected_before_execution(self):
        code, process, _, results = self.run_suite(duplicate_baseline=True)
        self.assertNotEqual(code, 0)
        process.assert_not_called()
        self.assertNotEqual(results[0]["status"], "passed")

    def test_successful_process_exit_does_not_hide_a_numerical_regression(self):
        code, process, _, results = self.run_suite(actual_sinrs=(19.0, 21.0, 22.0, 23.0))
        self.assertNotEqual(code, 0)
        self.assertEqual(process.call_count, 1)
        self.assertNotEqual(results[0]["status"], "passed")

    def test_target_requirement_is_separate_from_numerical_tolerance(self):
        actual = (19.99, 21.0, 22.0, 23.0)
        code, _, _, _ = self.run_suite(actual_sinrs=actual)
        self.assertEqual(code, 0)
        code, _, _, _ = self.run_suite(actual_sinrs=actual, extra_args=("--require-target",))
        self.assertNotEqual(code, 0)


if __name__ == "__main__":
    unittest.main()
