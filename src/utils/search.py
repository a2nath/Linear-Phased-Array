#!/usr/bin/env python3
"""Search separate scenario copies; every measured SINR comes from PhaseArray stdout.

This generalizes the temporary init-case runner. Geometry/phase formulas propose
settings only: they never substitute a computed SINR for an executable result.
Original scenarios, application source, and Git state are never modified.
"""

import argparse
import concurrent.futures
import copy
import csv
import ctypes
import hashlib
import json
import math
import os
from pathlib import Path, PureWindowsPath
import random
import re
import statistics
import subprocess
import sys
import threading
import time
import traceback


POWER = 'base_station_power_dBm_lut'
SCAN = 'base_station_scan_alpha_deg_lut'
BIND = 'base_to_mobile_station_id_selection_lut'
SPEED_OF_LIGHT = 300_000_000
INITIAL_PANELS = 16
PANEL_MAX = 512
PRINT_LOCK = threading.Lock()

RECORD = re.compile(
    r'^timeslot:\s*(\d+)\s+TX:(\d+)->RX:(\d+)\s+'
    r'power:\s*(\S+)\s+alpha:\s*(\S+)\s+'
    r'TX_placement:\s*\{\s*(\d+),\s*(\d+)\s*\}\s+'
    r'RX_placement:\s*\{\s*(\d+),\s*(\d+)\s*\}\s+'
    r'sinr:\s*(\S+)\s+dB')


def emit(**value):
    with PRINT_LOCK:
        print(json.dumps(value, allow_nan=False), flush=True)


def retry_file_operation(operation):
    for attempt in range(8):
        try:
            return operation()
        except PermissionError:
            if attempt == 7:
                raise
            time.sleep(0.05 * (attempt + 1))


def write_json(path, value):
    # Atomic checkpoints let readers inspect progress while evaluations continue.
    temporary = path.with_suffix(path.suffix + '.tmp')
    retry_file_operation(lambda: temporary.write_text(json.dumps(value, indent=2, allow_nan=False) + '\n', encoding='utf-8'))
    retry_file_operation(lambda: temporary.replace(path))


def sha256(path):
    return hashlib.sha256(retry_file_operation(path.read_bytes)).hexdigest()


def recorded_path(value):
    """Read Windows provenance paths from either Windows or WSL."""
    value = str(value)
    windows = PureWindowsPath(value)
    if os.name != 'nt' and windows.drive and windows.root:
        return Path('/mnt') / windows.drive.rstrip(':').lower() / Path(*windows.parts[1:])
    return Path(value)


def measurement_key(data, binary_hash):
    # Keep every other field, particularly bandwidth, frequency, and target.
    # Only the two cap aliases are admission metadata rather than RF settings.
    measured = {key: value for key, value in data.items()
                if key not in ('antenna_count_limit', 'base_station_antenna_counts_limit')}
    payload = dict(schema=1, executable_sha256=binary_hash, input=measured)
    encoded = json.dumps(payload, sort_keys=True, separators=(',', ':'))
    return hashlib.sha256(encoded.encode('utf-8')).hexdigest()


def append_json_line(stream, value):
    position = retry_file_operation(stream.tell)

    def append():
        # Truncate a partial tail before retrying; never duplicate a record.
        stream.seek(position)
        stream.truncate()
        stream.write(json.dumps(value, allow_nan=False) + '\n')
        stream.flush()

    retry_file_operation(append)


def tuple_tree(value):
    return tuple(tuple_tree(item) for item in value) if isinstance(value, list) else value


def clamp(value, low, high):
    return min(high, max(low, value))


def inside(point, rectangle):
    return all(rectangle[0][axis] <= point[axis] <= rectangle[1][axis] for axis in (0, 1))


def alias(data, *names):
    supplied = [name for name in names if name in data]
    if len(supplied) != 1:
        raise ValueError('Expected exactly one spelling of ' + names[0])
    return supplied[0]


class Scenario:
    def __init__(self, reference):
        self.reference = reference

        # The JSON fixes the experiment; candidates keep its carrier and bandwidth.
        self.frequency_hz = reference['frequency']
        self.bandwidth_hz = reference['bandwidth']
        for name, value in (('frequency', self.frequency_hz),
                            ('bandwidth', self.bandwidth_hz)):
            if (isinstance(value, bool) or not isinstance(value, (int, float))
                    or not math.isfinite(value) or value <= 0):
                raise ValueError(f'{name} must be a positive, finite scalar')

        self.wavelength = SPEED_OF_LIGHT / self.frequency_hz
        self.spacing_min = 0.2 * self.wavelength
        self.spacing_max = 0.7 * self.wavelength

        self.tx = reference['base_stations']
        self.rx = reference['mobile_stations']
        self.slots = (self.rx + self.tx - 1) // self.tx
        self.links = self.slots * self.tx
        self.target = reference['sinr_limit_dB']
        self.tx_key = alias(reference, 'base_station_location_range_meters', 'base_station_field_range_meters')
        self.rx_key = alias(reference, 'mobile_station_location_range_meters', 'mobile_station_field_range_meters')
        self.cap_key = alias(reference, 'base_station_antenna_counts_limit', 'antenna_count_limit')
        self.direction_key = alias(reference, 'base_station_theta_c_range_deg', 'base_station_theta_c_lim_deg')
        self.tx_region = reference[self.tx_key]
        self.rx_region = reference[self.rx_key]
        self.original_caps = list(reference[self.cap_key])
        self.power_low, self.power_high = reference['base_station_power_range_dBm']
        self.alpha_low, self.alpha_high = reference['base_station_scan_angle_range_deg']
        self.direction_low, self.direction_high = reference[self.direction_key]

        # Disjoint integer-coordinate rectangles partition the permitted TX region.
        # This avoids the airfield-specific y < 200 rule in the earlier runner.
        (x0, y0), (x1, y1) = self.tx_region
        (a, b), (c, d) = self.rx_region
        rectangles = [(x0, y0, min(x1, a - 1), y1),
                      (max(x0, c + 1), y0, x1, y1),
                      (max(x0, a), y0, min(x1, c), min(y1, b - 1)),
                      (max(x0, a), max(y0, d + 1), min(x1, c), y1)]
        self.free_rectangles = [(math.ceil(l), math.ceil(t), math.floor(r), math.floor(u))
                                for l, t, r, u in rectangles if l <= r and t <= u]
        if not self.free_rectangles:
            raise ValueError('TX rectangle has no integer points outside the closed RX region')
        self.mutable = {'plot', 'gui', 'timeslot', 'timeslots',
                        self.cap_key, 'base_station_location', 'base_station_theta_c',
                        'base_station_antenna_counts', 'antenna_spacing', POWER, SCAN, BIND}

    def valid_point(self, point):
        return inside(point, self.tx_region) and not inside(point, self.rx_region)

    def random_point(self, rng):
        weights = [(r - l + 1) * (u - t + 1) for l, t, r, u in self.free_rectangles]
        l, t, r, u = rng.choices(self.free_rectangles, weights=weights, k=1)[0]
        return [rng.randint(l, r), rng.randint(t, u)]

    def project_point(self, point):
        # Project to the nearest permissible integer rectangle, including its edges.
        choices = [[clamp(round(point[0]), l, r), clamp(round(point[1]), t, u)]
                   for l, t, r, u in self.free_rectangles]
        return min(choices, key=lambda p: math.dist(p, point))

    def direction(self, angle):
        return round(clamp(angle % 360, self.direction_low, self.direction_high), 6)

    def validate(self, data, baseline=False, allow_legacy_caps=False):
        if data.get('plot') is not False or data.get('gui') is not False:
            raise ValueError('Plot and GUI must be disabled in every evaluation')
        if (data['frequency'] != self.frequency_hz
                or data['bandwidth'] != self.bandwidth_hz):
            raise ValueError('Candidate frequency/bandwidth differs from the approved experiment')
        for key, value in self.reference.items():
            if key not in self.mutable and data.get(key) != value:
                raise ValueError('Changed protected scenario field: ' + key)
        caps = data[self.cap_key]
        if allow_legacy_caps:
            if len(caps) != self.tx or any(type(cap) is not int or not count <= cap <= PANEL_MAX
                    for count, cap in zip(data['base_station_antenna_counts'], caps)):
                raise ValueError('Measured legacy caps do not admit the actual counts')
        elif caps != [PANEL_MAX] * self.tx:
            raise ValueError('New evaluation inputs must use the configured temporary panel limits')
        for key in ('base_station_location', 'base_station_theta_c', 'base_station_antenna_counts', 'antenna_spacing'):
            if len(data[key]) != self.tx:
                raise ValueError('Wrong transmitter count for ' + key)
        points = data['base_station_location']
        if any(len(p) != 2 or any(type(v) is not int for v in p) or not self.valid_point(p) for p in points):
            raise ValueError('TX point is invalid or inside the closed RX rectangle')
        if len({tuple(p) for p in points}) != self.tx:
            raise ValueError('TX locations must be distinct')
        if any(type(n) is not int or not 1 <= n <= PANEL_MAX for n in data['base_station_antenna_counts']):
            raise ValueError('Panel count outside configured search limits')
        for value in data['base_station_theta_c']:
            if not math.isfinite(value) or not self.direction_low <= value <= self.direction_high:
                raise ValueError('Physical direction outside original bounds')
        for value in data['antenna_spacing']:
            if not math.isfinite(value) or value <= 0:
                raise ValueError('Invalid spacing')
            if not baseline and not self.spacing_min <= value <= self.spacing_max:
                raise ValueError('Spacing outside 0.2..0.7 wavelength')
        for key in (POWER, SCAN, BIND):
            if len(data[key]) != self.slots or any(len(row) != self.tx for row in data[key]):
                raise ValueError('Wrong schedule dimensions for ' + key)
        for row in data[POWER]:
            if any(not math.isfinite(v) or not self.power_low <= v <= self.power_high for v in row):
                raise ValueError('Power outside original bounds')
        for previous, current in zip(data[POWER], data[POWER][1:]):
            for a, b in zip(previous, current):
                if abs(a - b) > 1.000000001 or (not baseline and abs(a - b) != 1):
                    raise ValueError('New powers must change exactly +/-1 dB per TX per slot')
        if any(not math.isfinite(a) or not self.alpha_low <= a <= self.alpha_high for row in data[SCAN] for a in row):
            raise ValueError('Scan alpha outside original bounds')
        flattened = [client for row in data[BIND] for client in row]
        if any(type(client) is not int or not 1 <= client <= self.rx for client in flattened):
            raise ValueError('Client ID outside original 1-based range')
        if any(len(set(row)) != self.tx for row in data[BIND]):
            raise ValueError('Duplicate clients in a timeslot')
        if set(flattened) != set(range(1, self.rx + 1)):
            raise ValueError('Schedule does not cover all clients')
        if len(flattened) - len(set(flattened)) != self.links - self.rx:
            raise ValueError('Incorrect repeated-client count')


def parse_stdout(text, data, scenario):
    records = {}
    for line in text.splitlines():
        if not line.startswith('timeslot:'):
            continue
        match = RECORD.match(line)
        if not match:
            raise ValueError('Malformed scheduled stdout record: ' + line)
        ts, tx, rx = map(int, match.groups()[:3])
        power, alpha = map(float, match.groups()[3:5])
        x, y, rx_x, rx_y = map(int, match.groups()[5:9])
        sinr = float(match.group(10))
        key = (ts, tx)
        if key in records or not (0 <= ts < scenario.slots and 0 <= tx < scenario.tx):
            raise ValueError('Duplicate or unexpected stdout slot/TX')
        if rx != data[BIND][ts][tx] - 1:
            raise ValueError('Stdout RX differs from the scheduled binding')
        if [x, y] != data['base_station_location'][tx] or [rx_x, rx_y] != data['mobile_station_location'][rx]:
            raise ValueError('Stdout position differs from input')
        if abs(power - data[POWER][ts][tx]) > 0.0051 or abs(alpha - data[SCAN][ts][tx]) > 0.0051:
            raise ValueError('Stdout RF settings differ from input')
        if not all(math.isfinite(v) for v in (sinr, power, alpha)):
            raise ValueError('Nonfinite stdout value')
        records[key] = dict(timeslot=ts, tx_id=tx + 1, rx_id=rx + 1,
                            power_dbm=power, alpha_deg=alpha, tx_x=x, tx_y=y,
                            rx_x=rx_x, rx_y=rx_y, sinr_db=sinr)
    if set(records) != {(slot, tx) for slot in range(scenario.slots) for tx in range(scenario.tx)}:
        raise ValueError('Stdout does not contain every scheduled link exactly once')
    return [records[key] for key in sorted(records)]


def describe(rows, scenario):
    values = [row['sinr_db'] for row in rows]
    clients = {}
    for row in rows:
        client = row['rx_id']
        clients[client] = min(clients.get(client, math.inf), row['sinr_db'])
    shortfalls = [max(0.0, scenario.target - value) for value in clients.values()]
    return dict(min_sinr_db=min(values), mean_sinr_db=statistics.mean(clients.values()),
                max_sinr_db=max(values), stddev_db=statistics.pstdev(clients.values()),
                variance_db2=statistics.pvariance(clients.values()),
                sum_squared_shortfall=sum(value * value for value in shortfalls),
                worst_shortfall_db=max(shortfalls),
                clients_meeting_target=sum(value >= scenario.target for value in clients.values()),
                clients_above_target_plus_6db=sum(value > scenario.target + 6 for value in clients.values()),
                links_meeting_target=sum(value >= scenario.target for value in values),
                total_clients=len(clients), total_links=len(values),
                repeat_aggregation='worst scheduled SINR per distinct client')


def merit(result):
    stats = result['stats']
    return stats['sum_squared_shortfall'], -stats['min_sinr_db']


def feasible(result, scenario):
    return result is not None and result['stats']['links_meeting_target'] == scenario.links


def feasible_merit(result):
    panels = result['input']['base_station_antenna_counts']
    return sum(panels), max(panels), -result['stats']['min_sinr_db']


class Runner:
    def __init__(self, executable, input_file, output, seconds, seed, cache_sources=(), resume_state=None):
        self.executable = executable
        self.input_file = input_file
        self.reference = json.loads(input_file.read_text(encoding='utf-8-sig'))
        self.scenario = Scenario(self.reference)
        self.output = output
        self.output.mkdir(parents=True, exist_ok=False)
        (output / 'original.json').write_bytes(input_file.read_bytes())
        self.seed = seed
        self.started = time.monotonic()
        self.deadline = self.started + seconds
        self.count = self.failures = self.consecutive_failures = 0
        self.best = self.best_feasible = self.baseline = self.initial_panel = None
        self.confirmation_run = None
        self.confirmed = set()
        self.cache = {}
        self.cache_hits = self.cache_imported = self.executions_this_session = 0
        self.cache_source_lineage = []
        self.confirmed_refs = {}
        self.rng = random.Random(seed)
        self.resume_payload = None
        self.startup_mode = 'cold_start'
        self.phase = 'feasibility'
        self.stop_reason = 'running'
        self.last_progress = self.started
        self.history = retry_file_operation(lambda: (output / 'evaluations.jsonl').open('w', encoding='utf-8'))
        try:
            self.binary_hash = sha256(executable)
            write_json(output / 'provenance.json', dict(input=str(input_file), input_sha256=sha256(input_file),
                       executable=str(executable), executable_sha256=self.binary_hash,
                       script_sha256=sha256(Path(__file__)), seed=seed, budget_seconds=seconds,
                       frequency_hz=self.scenario.frequency_hz,
                       bandwidth_hz=self.scenario.bandwidth_hz,
                       command_line=list(sys.argv), parameter_precision='Full-precision spacing; angles rounded to six decimals',
                       derived_from='cpu-debug-win3/scenario-search-n77-continuation/search.py; stdout-only evaluation'))
            preparation_started = time.monotonic()
            for source in cache_sources:
                self.import_cache_source(Path(source))
            self.cache_history = retry_file_operation(lambda: (output / 'measurement-cache.jsonl').open('w', encoding='utf-8'))
            if resume_state is not None:
                self.load_resume_state(Path(resume_state))
            write_json(output / 'measurement-cache.json', dict(
                schema=1, executable_sha256=self.binary_hash, entries=self.cache,
                source_lineage=self.cache_source_lineage,
                validation='Index structure checked on import; raw input hash, provenance, failure markers, scenario, stdout, and measurement key checked on every hit'))
            self.cache_preparation_seconds = time.monotonic() - preparation_started
            provenance = json.loads((output / 'provenance.json').read_text(encoding='utf-8'))
            provenance.update(cache_sources=[str(Path(p).resolve()) for p in cache_sources],
                              cache_preparation_seconds=self.cache_preparation_seconds,
                              cache_entries_imported=self.cache_imported, preparation_outside_search_budget=True,
                              resume_state=str(resume_state) if resume_state else None,
                              bandwidth_hz=self.scenario.bandwidth_hz, temporary_panel_limit=PANEL_MAX)
            write_json(output / 'provenance.json', provenance)
            # Importing historical trials is preparation, not part of the new search budget.
            self.started = time.monotonic()
            self.deadline = self.started + seconds
            self.last_progress = self.started
        except Exception:
            # A rejected cache or incompatible resume must not leave Windows
            # handles open and make a later recovery fail with Access Denied.
            for name in ('cache_history', 'history'):
                stream = getattr(self, name, None)
                if stream is not None:
                    try:
                        retry_file_operation(stream.close)
                    except OSError:
                        pass
            raise

    def available(self, reserve=10):
        return time.monotonic() < self.deadline - reserve

    def append_history(self, record):
        append_json_line(self.history, record)

    def accept_result(self, result, baseline=False, label='trial'):
        if baseline:
            self.baseline = result
        elif self.best is None or merit(result) < merit(self.best):
            self.best = result
        if label == 'initial-panel-start':
            self.initial_panel = result
        # A cache hit supplies a measurement, not an independent confirmation.
        return result

    def validated_cached_result(self, key, entry):
        if entry['executable_sha256'] != self.binary_hash:
            raise ValueError('Cache executable hash differs')
        run = recorded_path(entry['run'])
        if (run / 'failure.json').exists():
            raise ValueError('Cache points to a failed process/evaluation: ' + str(run))
        if sha256(run / 'input.json') != entry['input_sha256']:
            raise ValueError('Cached raw input hash changed: ' + str(run))
        provenance = json.loads(recorded_path(entry['provenance']).read_text(encoding='utf-8-sig'))
        if provenance['executable_sha256'] != self.binary_hash:
            raise ValueError('Cached executable provenance differs: ' + str(run))
        result = self.result_from_run(run)
        self.scenario.validate(result['input'], baseline=entry.get('baseline', False), allow_legacy_caps=True)
        if measurement_key(result['input'], self.binary_hash) != key:
            raise ValueError('Cached measurement key differs: ' + str(run))
        return result

    def import_cache_source(self, source):
        """Import completed successful measurements; leave every source untouched."""
        source = recorded_path(source).resolve()
        if not source.exists():
            raise FileNotFoundError('Historical cache source does not exist: ' + str(source))
        if str(source) not in self.cache_source_lineage:
            self.cache_source_lineage.append(str(source))
        if source.is_dir() and not (source / 'provenance.json').exists():
            children = [p.parent for p in source.glob('*/provenance.json')
                        if p.parent.name == self.input_file.stem]
            for child in children:
                self.import_cache_source(child)
            return

        def add(key, entry):
            if entry.get('executable_sha256') != self.binary_hash:
                return
            run = recorded_path(entry['run'])
            if (run / 'failure.json').exists():
                raise ValueError('Historical cache entry has a failure marker: ' + str(run))
            if not (run / 'stdout.log').is_file():
                raise FileNotFoundError('Historical stdout is missing: ' + str(run))
            if sha256(run / 'input.json') != entry['input_sha256']:
                raise ValueError('Historical input hash changed: ' + str(run))
            data = json.loads((run / 'input.json').read_text(encoding='utf-8-sig'))
            # Different bandwidths/scenarios are deliberately not imported.
            try:
                self.scenario.validate(data, baseline=entry.get('baseline', False), allow_legacy_caps=True)
            except ValueError:
                return
            actual_key = measurement_key(data, self.binary_hash)
            if key is not None and key != actual_key:
                raise ValueError('Historical index key changed: ' + str(run))
            proof = json.loads(recorded_path(entry['provenance']).read_text(encoding='utf-8-sig'))
            if proof['executable_sha256'] != self.binary_hash:
                raise ValueError('Historical executable provenance changed: ' + str(run))
            if actual_key not in self.cache:
                self.cache[actual_key] = entry
                self.cache_imported += 1

        index = source if source.is_file() else source / 'measurement-cache.json'
        if index.exists():
            snapshot = json.loads(index.read_text(encoding='utf-8-sig'))
            if not isinstance(snapshot, dict) or snapshot.get('schema') != 1:
                raise ValueError('Unsupported measurement-cache schema')
            index_binary = snapshot.get('executable_sha256')
            if not isinstance(index_binary, str) or re.fullmatch(r'[0-9a-f]{64}', index_binary) is None:
                raise ValueError('Malformed measurement-cache executable hash')
            if index_binary != self.binary_hash:
                return
            entries = snapshot.get('entries')
            if not isinstance(entries, dict):
                raise ValueError('Measurement-cache entries must be an object')
            lineage = snapshot.get('source_lineage', [])
            if not isinstance(lineage, list) or any(not isinstance(item, str) for item in lineage):
                raise ValueError('Malformed measurement-cache source lineage')
            for item in lineage:
                if item not in self.cache_source_lineage:
                    self.cache_source_lineage.append(item)

            def add_index_entry(key, entry):
                # A persistent index is a lookup directory, not SINR evidence.
                # Do not reopen thousands of raw trials during every reload.
                # validated_cached_result() checks all evidence on each hit.
                fields = {'run', 'input_sha256', 'executable_sha256', 'baseline', 'provenance'}
                if not isinstance(key, str) or re.fullmatch(r'[0-9a-f]{64}', key) is None:
                    raise ValueError('Malformed measurement-cache key')
                if not isinstance(entry, dict) or set(entry) != fields:
                    raise ValueError('Malformed measurement-cache entry')
                if any(not isinstance(entry[name], str) or not entry[name] for name in fields - {'baseline'}):
                    raise ValueError('Malformed measurement-cache paths or hashes')
                if type(entry['baseline']) is not bool or re.fullmatch(r'[0-9a-f]{64}', entry['input_sha256']) is None:
                    raise ValueError('Malformed measurement-cache input hash or baseline flag')
                if entry['executable_sha256'] != self.binary_hash:
                    raise ValueError('Measurement-cache entry executable differs from index')
                if key not in self.cache:
                    self.cache_imported += 1
                self.cache[key] = entry

            for key, entry in entries.items():
                add_index_entry(key, entry)
            history = index.with_suffix('.jsonl')
            if history.exists():
                for line in history.read_text(encoding='utf-8-sig').splitlines():
                    if line.strip():
                        item = json.loads(line)
                        if not isinstance(item, dict) or 'key' not in item:
                            raise ValueError('Malformed measurement-cache journal entry')
                        add_index_entry(item.pop('key'), item)
            return

        provenance_path = source / 'provenance.json'
        proof = json.loads(provenance_path.read_text(encoding='utf-8-sig'))
        if proof['executable_sha256'] != self.binary_hash:
            return
        for line in (source / 'evaluations.jsonl').read_text(encoding='utf-8-sig').splitlines():
            if not line.strip():
                continue
            item = json.loads(line)
            if 'error' in item or item.get('event') == 'cache_hit' or 'input_sha256' not in item:
                continue
            add(None, dict(run=item['run'], input_sha256=item['input_sha256'],
                           executable_sha256=self.binary_hash, baseline=item.get('label') == 'baseline',
                           provenance=str(provenance_path)))

    def result_ref(self, result):
        return None if result is None else dict(run=result['run'], input_sha256=result['input_sha256'])

    def read_result_ref(self, reference, baseline=False):
        if reference is None:
            return None
        run = recorded_path(reference['run'])
        if sha256(run / 'input.json') != reference['input_sha256']:
            raise ValueError('Resume measurement input hash changed')
        result = self.result_from_run(run)
        self.scenario.validate(result['input'], baseline=baseline, allow_legacy_caps=True)
        return result

    def policy(self):
        return dict(frequency_hz=self.scenario.frequency_hz,
                    bandwidth_hz=self.scenario.bandwidth_hz, panel_max=PANEL_MAX,
                    seed=self.seed, python=[sys.version_info.major, sys.version_info.minor])

    def save_optimizer_state(self, current, **search_state):
        # Called only after the optimizer has completed an entire decision step.
        # Report checkpoints inside evaluate() must never save RNG/loop state.
        results = {name: self.result_ref(value) for name, value in dict(
            current=current, best=self.best, best_feasible=self.best_feasible,
            baseline=self.baseline, initial_panel=self.initial_panel).items()}
        state = dict(schema=1, executable_sha256=self.binary_hash,
                     script_sha256=sha256(Path(__file__)), reference_sha256=sha256(self.input_file),
                     policy=self.policy(), rng_state=self.rng.getstate(), results=results,
                     counters=dict(count=self.count, cache_hits=self.cache_hits, failures=self.failures,
                                   consecutive_failures=self.consecutive_failures),
                     confirmed_refs=self.confirmed_refs, confirmation_run=self.confirmation_run,
                     phase=self.phase, search_state=search_state)
        write_json(self.output / 'optimizer-state.json', state)

    def load_resume_state(self, path):
        state = json.loads(path.read_text(encoding='utf-8-sig'))
        expected = dict(schema=1, executable_sha256=self.binary_hash,
                        script_sha256=sha256(Path(__file__)), reference_sha256=sha256(self.input_file),
                        policy=self.policy())
        if any(state.get(key) != value for key, value in expected.items()):
            raise ValueError('Exact resume policy, reference, executable, or script differs; use a warm start instead')
        if path.parent != self.output:
            self.import_cache_source(path.parent)
        loaded = {name: self.read_result_ref(value, baseline=name == 'baseline')
                  for name, value in state['results'].items()}
        confirmed = {}
        for key, references in state['confirmed_refs'].items():
            first = self.read_result_ref(references['candidate'])
            second = self.read_result_ref(references['confirmation'])
            if key != first['input_sha256'] or first['input'] != second['input'] or first['rows'] != second['rows']:
                raise ValueError('Persisted confirmation does not reproduce the candidate')
            if not feasible(first, self.scenario):
                raise ValueError('Persisted confirmation does not meet the target')
            confirmed[key] = references
        if loaded['best_feasible'] and loaded['best_feasible']['input_sha256'] not in confirmed:
            raise ValueError('Resume incumbent lacks a verified confirmation')
        for name in ('best', 'best_feasible', 'baseline', 'initial_panel'):
            setattr(self, name, loaded[name])
        self.confirmed_refs = confirmed
        self.confirmed = set(confirmed)
        self.confirmation_run = state['confirmation_run']
        self.count = state['counters']['count']
        self.cache_hits = state['counters']['cache_hits']
        self.failures = state['counters']['failures']
        self.consecutive_failures = state['counters']['consecutive_failures']
        self.rng.setstate(tuple_tree(state['rng_state']))
        self.phase = state['phase']
        self.resume_payload = dict(current=loaded['current'], search_state=state['search_state'])
        self.startup_mode = 'exact_resume'

    def result_from_run(self, run):
        run = recorded_path(run)
        data = json.loads(retry_file_operation(lambda: (run / 'input.json').read_text(encoding='utf-8')))
        rows = parse_stdout(retry_file_operation(lambda: (run / 'stdout.log').read_text(encoding='utf-8-sig', errors='replace')), data, self.scenario)
        return dict(input=data, rows=rows, stats=describe(rows, self.scenario), run=str(run),
                    input_sha256=sha256(run / 'input.json'))

    def progress(self, force=False):
        if force or time.monotonic() - self.last_progress >= 30:
            self.last_progress = time.monotonic()
            emit(event='progress', scenario=self.input_file.name, phase=self.phase,
                 evaluations=self.count, failures=self.failures,
                 elapsed_seconds=round(self.last_progress - self.started, 1), cache_hits=self.cache_hits,
                 best=self.best['stats'] if self.best else None,
                 feasible_panels=self.best_feasible['input']['base_station_antenna_counts'] if self.best_feasible else None)
            self.checkpoint()

    def checkpoint(self):
        chosen = self.best_feasible or self.best
        counts = chosen['input']['base_station_antenna_counts'] if chosen else None
        increases = [dict(tx_id=tx + 1, original_limit=limit, selected_count=counts[tx],
                          required_increase=max(0, counts[tx] - limit))
                     for tx, limit in enumerate(self.scenario.original_caps)] if counts else []
        report = dict(scenario=self.input_file.name, phase=self.phase, stop_reason=self.stop_reason,
                      elapsed_seconds=round(time.monotonic() - self.started, 3), evaluations=self.count,
                      failures=self.failures, seed=self.seed,
                      frequency_hz=self.scenario.frequency_hz,
                      bandwidth_hz=self.scenario.bandwidth_hz,
                      cache_hits=self.cache_hits, cache_imported=self.cache_imported,
                      executions_this_session=self.executions_this_session, startup_mode=self.startup_mode,
                      hard_deadline_epoch=getattr(self, 'hard_deadline_epoch', None),
                      metric_source='PhaseArray stdout only; no surrogate SINR scores', gui=False, plot=False,
                      tx_count=self.scenario.tx, client_count=self.scenario.rx, timeslots=self.scenario.slots,
                      scheduled_links=self.scenario.links, target_db=self.scenario.target,
                      spacing_wavelength_bounds=[0.2, 0.7], temporary_panel_search_limit=PANEL_MAX,
                      original_panel_limits=self.scenario.original_caps,
                      selected_panel_counts=counts, panel_limit_comparison=increases,
                      exceeds_original_limits=any(row['required_increase'] for row in increases),
                      baseline=self.baseline['stats'] if self.baseline else None,
                      initial_panel_count=INITIAL_PANELS,
                      initial_panel_start=self.initial_panel['stats'] if self.initial_panel else None,
                      best_stats=chosen['stats'] if chosen else None,
                      best_run=chosen['run'] if chosen else None, confirmation_run=self.confirmation_run,
                      executable=str(self.executable), executable_sha256=self.binary_hash,
                      passed=self.best_feasible is not None,
                      optimality='Smallest feasible panel total found within the budget; no global-minimum claim')
        write_json(self.output / 'report.json', report)
        if chosen:
            exported = copy.deepcopy(chosen['input'])
            exported[self.scenario.cap_key] = [max(limit, count) for limit, count in zip(self.scenario.original_caps, counts)]
            write_json(self.output / 'candidate.json', exported)
            write_json(self.output / 'best-result.json', chosen)
            def save_links():
                # Retry the complete overwrite, so a partial attempt is replaced.
                with (self.output / 'links.csv').open('w', newline='', encoding='utf-8') as stream:
                    writer = csv.DictWriter(stream, fieldnames=list(chosen['rows'][0]))
                    writer.writeheader()
                    writer.writerows(chosen['rows'])
            retry_file_operation(save_links)
            write_json(self.output / 'parameter-changes.json',
                       {key: dict(original=self.reference.get(key), candidate=value)
                        for key, value in exported.items() if self.reference.get(key) != value})

    def evaluate(self, data, label='trial', baseline=False, force=False, cache_only=False):
        # Ordinary proposals receive the new cap policy on a working copy. A
        # confirmation deliberately preserves the exact measured legacy JSON.
        data = copy.deepcopy(data)
        if not force:
            data[self.scenario.cap_key] = [PANEL_MAX] * self.scenario.tx
        self.scenario.validate(data, baseline=baseline, allow_legacy_caps=force)
        key = measurement_key(data, self.binary_hash)
        if not force and key in self.cache:
            entry = self.cache[key]
            result = self.validated_cached_result(key, entry)
            self.cache_hits += 1
            self.accept_result(result, baseline=baseline, label=label)
            self.append_history(dict(event='cache_hit', label=label, measurement_key=key,
                                     reused_from=result['run'], input_sha256=result['input_sha256'],
                                     cache_hits=self.cache_hits, stats=result['stats']))
            self.progress()
            return result
        if cache_only:
            return None
        if not self.available(reserve=0.25 if force else 10):
            return None
        self.count += 1
        self.executions_this_session += 1
        run = self.output / 'runs' / ('%06d-%s' % (self.count, label))
        run.mkdir(parents=True)
        write_json(run / 'input.json', data)
        started = time.monotonic()
        command = [str(self.executable), '--file', str(run / 'input.json'), '--output_dir', str(run)]
        try:
            timeout = max(0.1, min(20, self.deadline - started))
            with (run / 'stdout.log').open('wb') as stdout, (run / 'stderr.log').open('wb') as stderr:
                process = subprocess.run(command, cwd=run, stdout=stdout, stderr=stderr, timeout=timeout)
            if process.returncode:
                raise RuntimeError('Executable exit code %d' % process.returncode)
            result = self.result_from_run(run)
            entry = dict(run=str(run), input_sha256=result['input_sha256'],
                         executable_sha256=self.binary_hash, baseline=baseline,
                         provenance=str(self.output / 'provenance.json'))
            self.cache[key] = entry
            append_json_line(self.cache_history, dict(key=key, **entry))
            self.consecutive_failures = 0
            self.accept_result(result, baseline=baseline, label=label)
            record = dict(evaluation=self.count, label=label, run=str(run),
                          seconds=round(time.monotonic() - started, 6),
                          input_sha256=result['input_sha256'], panels=data['base_station_antenna_counts'], stats=result['stats'])
        except (OSError, ValueError, RuntimeError, subprocess.TimeoutExpired) as error:
            result = None
            self.failures += 1
            self.consecutive_failures += 1
            record = dict(evaluation=self.count, label=label, run=str(run), error=str(error))
            write_json(run / 'failure.json', record)
            if self.failures <= 3:
                emit(event='evaluation_error', scenario=self.input_file.name, **record)
        self.append_history(record)
        if self.consecutive_failures >= 3:
            raise RuntimeError('Three consecutive executable evaluations failed; inspect preserved stderr')
        self.progress()
        return result

    def confirm(self, result):
        if not feasible(result, self.scenario):
            return False
        if self.best_feasible and feasible_merit(result) >= feasible_merit(self.best_feasible):
            return True
        key = result['input_sha256']
        if key not in self.confirmed:
            repeat = self.evaluate(result['input'], 'confirmation', force=True)
            if not feasible(repeat, self.scenario):
                return False
            if [row['sinr_db'] for row in repeat['rows']] != [row['sinr_db'] for row in result['rows']]:
                raise RuntimeError('Passing candidate did not reproduce its printed SINRs')
            self.confirmed.add(key)
            self.confirmed_refs[key] = dict(candidate=self.result_ref(result), confirmation=self.result_ref(repeat))
            self.confirmation_run = repeat['run']
        self.best_feasible = result
        self.phase = 'panel_reduction'
        self.checkpoint()
        return True


def phase(data, scenario, tx, client):
    x, y = data['base_station_location'][tx]
    rx, ry = data['mobile_station_location'][client - 1]
    relative = math.atan2(ry - y, rx - x) - math.radians(data['base_station_theta_c'][tx])
    return 360 * data['antenna_spacing'][tx] / scenario.wavelength * math.sin(relative)


def aim(data, scenario, slot, tx):
    return round(clamp(-phase(data, scenario, tx, data[BIND][slot][tx]), scenario.alpha_low, scenario.alpha_high), 6)


def steer(data, scenario, tx=None):
    for slot in range(scenario.slots):
        for column in range(scenario.tx) if tx is None else (tx,):
            data[SCAN][slot][column] = aim(data, scenario, slot, column)


def phase_suggestions(data, scenario, slot, tx):
    choices = [aim(data, scenario, slot, tx)]
    count = data['base_station_antenna_counts'][tx]
    for other, client in enumerate(data[BIND][slot]):
        if other == tx:
            continue
        shift = phase(data, scenario, tx, client)
        for null in range(1, count):
            for cycle in (-1, 0, 1):
                alpha = 360 * (null / count + cycle) - shift
                if scenario.alpha_low <= alpha <= scenario.alpha_high:
                    choices.append(round(alpha, 6))
    return list(dict.fromkeys(choices))


def make_path(rng, scenario, start, old=None):
    values = [int(clamp(round(start), math.ceil(scenario.power_low), math.floor(scenario.power_high)))]
    for slot in range(1, scenario.slots):
        choices = [values[-1] + change for change in (-1, 1)
                   if scenario.power_low <= values[-1] + change <= scenario.power_high]
        if not choices:
            raise ValueError('Power bounds do not permit exact +/-1 dB steps')
        values.append(min(choices, key=lambda p: abs(p - old[slot])) if old is not None else rng.choice(choices))
    return values


def set_path(data, tx, path):
    for slot, value in enumerate(path):
        data[POWER][slot][tx] = value


def evaluation_copy(reference, scenario):
    data = copy.deepcopy(reference)
    data.update(plot=False, gui=False, timeslot=0)
    data.pop('timeslots', None)
    data[scenario.cap_key] = [PANEL_MAX] * scenario.tx
    return data


def initial_candidate(reference, scenario, rng):
    data = evaluation_copy(reference, scenario)
    data['base_station_antenna_counts'] = [INITIAL_PANELS] * scenario.tx
    data['antenna_spacing'] = [0.5 * scenario.wavelength] * scenario.tx
    for tx in range(scenario.tx):
        old = [row[tx] for row in data[POWER]]
        set_path(data, tx, make_path(rng, scenario, old[0], old=old))
    steer(data, scenario)
    return data


def balanced_bindings(data, scenario, rng):
    # Balanced nearest-TX allocation supplies each transmitter exactly one client
    # per slot. Any spare slots repeat clients, without simultaneous duplicates.
    clients = list(range(1, scenario.rx + 1))
    rng.shuffle(clients)
    columns = [[] for _ in range(scenario.tx)]
    for client in clients:
        point = data['mobile_station_location'][client - 1]
        available = [tx for tx in range(scenario.tx) if len(columns[tx]) < scenario.slots]
        tx = min(available, key=lambda i: math.dist(point, data['base_station_location'][i]))
        columns[tx].append(client)
    for column in columns:
        while len(column) < scenario.slots:
            column.append(rng.choice([client for client in range(1, scenario.rx + 1) if client not in column]))
        rng.shuffle(column)
    for _ in range(100):
        duplicates = [(s, t) for s in range(scenario.slots) for t in range(scenario.tx)
                      if columns[t][s] in [columns[k][s] for k in range(t)]]
        if not duplicates:
            return [[columns[tx][slot] for tx in range(scenario.tx)] for slot in range(scenario.slots)]
        slot, tx = duplicates[0]
        candidates = [other for other in range(scenario.slots) if other != slot
                      and columns[tx][other] not in [columns[k][slot] for k in range(scenario.tx) if k != tx]
                      and columns[tx][slot] not in [columns[k][other] for k in range(scenario.tx) if k != tx]]
        if not candidates:
            break
        other = rng.choice(candidates)
        columns[tx][slot], columns[tx][other] = columns[tx][other], columns[tx][slot]
    return copy.deepcopy(scenario.reference[BIND])


def restart_candidate(reference, scenario, rng, index, incumbent=None):
    data = initial_candidate(reference, scenario, rng)
    # Increasing counts are deliberately explored rather than relying on a rare
    # random panel mutation to discover arrays above the original six-panel cap.
    levels = (32, 64, 128, 256, 512, 16, 8, 4)
    level = levels[index % len(levels)]
    data['base_station_antenna_counts'] = [level] * scenario.tx
    if index % 3 == 1 and incumbent:
        data = copy.deepcopy(incumbent['input'])
        data['base_station_antenna_counts'] = [level] * scenario.tx
    elif index % 3 == 2:
        points = []
        while len(points) < scenario.tx:
            point = scenario.random_point(rng)
            if point not in points:
                points.append(point)
        data['base_station_location'] = points
    data['antenna_spacing'] = [rng.uniform(0.3, 0.7) * scenario.wavelength for _ in range(scenario.tx)]
    data[BIND] = balanced_bindings(data, scenario, rng)
    for tx in range(scenario.tx):
        clients = [row[tx] for row in data[BIND]]
        cx = statistics.mean(data['mobile_station_location'][i - 1][0] for i in clients)
        cy = statistics.mean(data['mobile_station_location'][i - 1][1] for i in clients)
        x, y = data['base_station_location'][tx]
        data['base_station_theta_c'][tx] = scenario.direction(math.degrees(math.atan2(cy - y, cx - x)) + rng.uniform(-8, 8))
        set_path(data, tx, make_path(rng, scenario, rng.choice((18, 23, 27, 29))))
    steer(data, scenario)
    return data


def preserve_steering(before, after, scenario, tx):
    # A global geometry change should not erase every learned slot-specific phase.
    for slot in range(scenario.slots):
        client = before[BIND][slot][tx]
        corrected = before[SCAN][slot][tx] + phase(before, scenario, tx, client) - phase(after, scenario, tx, client)
        after[SCAN][slot][tx] = round(clamp(corrected, scenario.alpha_low, scenario.alpha_high), 6)


def propose(current, scenario, rng, step, panels_mutable=True):
    before = current['input']
    data = copy.deepcopy(before)
    weak = sorted(current['rows'], key=lambda row: row['sinr_db'])
    row = rng.choice(weak[:max(scenario.tx, min(len(weak), int(len(weak) * 0.15)))])
    slot, tx = row['timeslot'], row['tx_id'] - 1
    choice = rng.random()

    if choice < 0.53:
        if rng.random() < 0.55:
            tx = rng.randrange(scenario.tx)
        if rng.random() < 0.5:
            alpha = rng.choice(phase_suggestions(data, scenario, slot, tx))
        else:
            alpha = data[SCAN][slot][tx] + rng.choice((-1, 1)) * rng.choice((0.02, 0.1, 0.5, 2, 5, 15, 45)) * max(step, 0.1)
        data[SCAN][slot][tx] = round(clamp(alpha, scenario.alpha_low, scenario.alpha_high), 6)

    elif choice < 0.64:
        other_slot, other_tx = rng.randrange(scenario.slots), rng.randrange(scenario.tx)
        data[BIND][slot][tx], data[BIND][other_slot][other_tx] = data[BIND][other_slot][other_tx], data[BIND][slot][tx]
        if len(set(data[BIND][slot])) != scenario.tx or len(set(data[BIND][other_slot])) != scenario.tx:
            return copy.deepcopy(before)
        data[SCAN][slot][tx] = aim(data, scenario, slot, tx)
        data[SCAN][other_slot][other_tx] = aim(data, scenario, other_slot, other_tx)

    elif choice < 0.76:
        tx = rng.randrange(scenario.tx)
        old = [row[tx] for row in data[POWER]]
        if rng.random() < 0.7:
            shift = rng.choice((-5, -2, -1, 1, 2, 5))
            if min(old) + shift >= scenario.power_low and max(old) + shift <= scenario.power_high:
                set_path(data, tx, [p + shift for p in old])
        else:
            # Flip a local two-step peak into a trough (or vice versa). This keeps
            # all remaining slots and exact +/-1 step constraints intact.
            possibilities = [s for s in range(1, scenario.slots - 1) if old[s - 1] == old[s + 1]]
            if possibilities:
                selected = rng.choice(possibilities)
                other = 2 * old[selected - 1] - old[selected]
                if scenario.power_low <= other <= scenario.power_high:
                    data[POWER][selected][tx] = other

    elif choice < 0.84:
        tx = rng.randrange(scenario.tx)
        data['base_station_theta_c'][tx] = scenario.direction(before['base_station_theta_c'][tx] + rng.choice((-1, 1)) * rng.choice((0.1, 0.5, 2, 5, 15)) * step)
        preserve_steering(before, data, scenario, tx)

    elif choice < 0.90:
        tx = rng.randrange(scenario.tx)
        data['antenna_spacing'][tx] = clamp(
            before['antenna_spacing'][tx]
            + rng.choice((-1, 1)) * rng.choice((0.001, 0.005, 0.02, 0.05))
            * scenario.wavelength * step,
            scenario.spacing_min, scenario.spacing_max)
        preserve_steering(before, data, scenario, tx)

    elif choice < 0.96:
        tx = rng.randrange(scenario.tx)
        x, y = before['base_station_location'][tx]
        width = scenario.tx_region[1][0] - scenario.tx_region[0][0]
        height = scenario.tx_region[1][1] - scenario.tx_region[0][1]
        axis = rng.randrange(2)
        point = [x, y]
        point[axis] += rng.choice((-1, 1)) * max(1, round((width, height)[axis] * rng.choice((0.002, 0.01, 0.03, 0.08)) * step))
        point = scenario.project_point(point)
        if point not in [p for t, p in enumerate(before['base_station_location']) if t != tx]:
            data['base_station_location'][tx] = point
            preserve_steering(before, data, scenario, tx)

    elif panels_mutable:
        tx = rng.randrange(scenario.tx)
        count = data['base_station_antenna_counts'][tx]
        if rng.random() < 0.5:
            proposed = count + rng.choice((-1, 1, 2))
        else:
            proposed = rng.choice((count * 2, count // 2))
        data['base_station_antenna_counts'][tx] = clamp(proposed, 4, PANEL_MAX)
    return data



def reduction_counts(count):
    # These are trials, not monotonic feasibility bounds. A failed count never
    # discards the intervening counts: grating/null behavior need not be monotone.
    choices = []
    half = count // 2
    while half >= 1:
        choices.append(half)
        half //= 2
    power = 1
    while power < count:
        power *= 2
    power //= 2
    while power >= 1:
        if count - power >= 1:
            choices.append(count - power)
        power //= 2
    return list(dict.fromkeys(choices))


def reduction_trials(panels):
    # Round-robin TXs before trying the next reduction size for each TX.
    choices = [reduction_counts(count) for count in panels]
    return [(tx, counts[level]) for level in range(max(map(len, choices), default=0))
            for tx, counts in enumerate(choices) if level < len(counts)]


def search(runner, check_only=False, warm_start=None):
    scenario, reference = runner.scenario, runner.reference
    rng = runner.rng
    if check_only:
        baseline = runner.evaluate(evaluation_copy(reference, scenario), 'baseline', baseline=True)
        runner.stop_reason = 'baseline_only' if baseline is not None else 'baseline_failed'
        if baseline is not None:
            emit(event='baseline', scenario=runner.input_file.name, stats=baseline['stats'])
        return
    if runner.resume_payload is not None:
        current = runner.resume_payload['current']
        state = runner.resume_payload['search_state']
        stall, restart, iteration = state['stall'], state['restart'], state['iteration']
        reduction_attempt = state['reduction_attempt']
        reduction_schedule = [tuple(item) for item in state['reduction_schedule']]
    else:
        if warm_start is not None:
            # Continue from the retained basin before considering any fresh start.
            # Known measurements are reused; these calls never re-execute a hit.
            saved = json.loads(warm_start.read_text(encoding='utf-8-sig'))
            saved = saved.get('input', saved)
            runner.startup_mode = 'warm_continuation'
            current = runner.evaluate(saved, 'warm-start')
            if current is None:
                runner.stop_reason = 'warm_start_failed'
                return
            runner.evaluate(evaluation_copy(reference, scenario), 'baseline', baseline=True, cache_only=True)
            runner.evaluate(initial_candidate(reference, scenario, rng), 'initial-panel-start', cache_only=True)
        else:
            baseline = runner.evaluate(evaluation_copy(reference, scenario), 'baseline', baseline=True)
            if baseline is None:
                runner.stop_reason = 'baseline_failed'
                return
            emit(event='baseline', scenario=runner.input_file.name, stats=baseline['stats'])
            current = runner.evaluate(initial_candidate(reference, scenario, rng), 'initial-panel-start')
            if current is None:
                runner.stop_reason = 'initial_panel_start_failed'
                return
        runner.confirm(current)
        stall = restart = iteration = 0
        reduction_attempt = 0
        reduction_schedule = []
        runner.save_optimizer_state(current, stall=stall, restart=restart, iteration=iteration,
                                    reduction_attempt=reduction_attempt, reduction_schedule=reduction_schedule)

    while runner.available():
        iteration += 1
        if runner.best_feasible:
            if sum(runner.best_feasible['input']['base_station_antenna_counts']) == scenario.tx:
                runner.stop_reason = 'all_transmitters_at_one_panel'
                break
            # Retain the known feasible configuration while testing a smaller
            # panel total and repairing any resulting weak links locally.
            if not reduction_schedule or stall >= 90:
                seed = runner.best_feasible
                data = copy.deepcopy(seed['input'])
                if not reduction_schedule:
                    reduction_schedule = reduction_trials(data['base_station_antenna_counts'])
                tx, count = reduction_schedule[reduction_attempt % len(reduction_schedule)]
                data['base_station_antenna_counts'][tx] = count
                tested = runner.evaluate(data, 'reduce-tx-%d-to-%d' % (tx + 1, count))
                reduction_attempt += 1
                stall = 0
                if tested is not None:
                    current = tested
            else:
                candidate = propose(current, scenario, rng, (1.0, 0.4, 0.1)[min(2, stall // 30)], panels_mutable=False)
                tested = runner.evaluate(candidate)
                if tested is not None and merit(tested) < merit(current):
                    current = tested
                    stall = max(0, stall - 10)
                else:
                    stall += 1
            previous_incumbent = runner.best_feasible['input_sha256']
            runner.confirm(current)
            if runner.best_feasible['input_sha256'] != previous_incumbent:
                # Only a newly confirmed improvement restarts the trial schedule.
                reduction_schedule = reduction_trials(runner.best_feasible['input']['base_station_antenna_counts'])
                reduction_attempt = 0
                stall = 90
        else:
            # Give large schedules proportionately more local work before a
            # restart; every restart also explores a deliberate panel level.
            if stall >= max(180, scenario.links) or iteration % max(1200, scenario.links * 8) == 0:
                candidate = restart_candidate(reference, scenario, rng, restart, runner.best)
                restart += 1
                tested = runner.evaluate(candidate, 'restart-%d' % restart)
                if tested is not None:
                    current = tested
                stall = 0
            else:
                step = (1.0, 0.5, 0.15, 0.03)[min(3, stall // max(45, scenario.links // 4))]
                candidate = propose(current, scenario, rng, step)
                tested = runner.evaluate(candidate)
                if tested is not None and merit(tested) < merit(current):
                    current = tested
                    stall = max(0, stall - 20)
                else:
                    stall += 1
            runner.confirm(current)
        # RNG, accepted current result, and all loop counters now describe the
        # same completed iteration. Report writes inside evaluate() cannot do this.
        runner.save_optimizer_state(current, stall=stall, restart=restart, iteration=iteration,
                                    reduction_attempt=reduction_attempt, reduction_schedule=reduction_schedule)
        runner.progress()

    if runner.stop_reason == 'running':
        runner.stop_reason = 'budget_exhausted_with_verified_candidate' if runner.best_feasible else 'budget_exhausted_without_feasible_candidate'


def run_case(executable, input_file, output, seconds, seed, check_only, warm_start=None, deadline_epoch=None, cache_sources=(), resume_state=None):
    if deadline_epoch is not None:
        seconds = min(seconds, max(0.1, deadline_epoch - time.time()))
    runner = Runner(executable, input_file, output, seconds, seed, cache_sources, resume_state)
    runner.hard_deadline_epoch = deadline_epoch
    if deadline_epoch is not None:
        runner.deadline = min(runner.deadline, time.monotonic() + max(0.0, deadline_epoch - time.time()))
        provenance_path = output / 'provenance.json'
        provenance = json.loads(provenance_path.read_text(encoding='utf-8'))
        provenance['hard_deadline_epoch'] = deadline_epoch
        write_json(provenance_path, provenance)
    try:
        search(runner, check_only=check_only, warm_start=warm_start)
    except Exception as error:
        runner.stop_reason = 'runner_error'
        write_json(output / 'runner-error.json', dict(error=repr(error), traceback=traceback.format_exc()))
        emit(event='runner_error', scenario=input_file.name, error=repr(error))
    finally:
        runner.progress(force=True)
        retry_file_operation(runner.history.close)
        retry_file_operation(runner.cache_history.close)
    result = json.loads((output / 'report.json').read_text(encoding='utf-8'))
    emit(event='finished', scenario=input_file.name, passed=result['passed'], report=str(output / 'report.json'))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--executable', type=Path, required=True)
    parser.add_argument('--tests-dir', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--seconds', type=float, default=3600)
    parser.add_argument('--seed', type=int, default=43)
    parser.add_argument('--jobs', type=int, default=5)
    parser.add_argument('--include-init', action='store_true', help='Also search a separate n77 copy of init_test.json')
    parser.add_argument('--case', action='append', help='Scenario filename or stem; repeat to select several')
    parser.add_argument('--check-only', action='store_true')
    parser.add_argument('--warm-start', type=Path)
    parser.add_argument('--deadline-epoch', type=float)
    parser.add_argument('--panel-max', type=int, default=512)
    parser.add_argument('--cache-from', type=Path, action='append', default=[])
    parser.add_argument('--resume-state', type=Path)

    args = parser.parse_args()
    if args.resume_state and args.warm_start:
        parser.error('--resume-state and --warm-start are separate modes')
    if args.panel_max < max((32, 64, 128, 256, 512, 16, 8, 4)):
        parser.error('Panel ceiling must admit the existing restart schedule')
    global PANEL_MAX
    PANEL_MAX = args.panel_max
    if args.seconds <= 0 or args.jobs < 1:

        parser.error('Seconds and jobs must be positive')
    if os.name == 'nt':
        ctypes.windll.kernel32.SetErrorMode(0x8003)
    executable = args.executable.resolve()
    if not executable.is_file():
        parser.error('Executable does not exist: ' + str(executable))
    selected = set(args.case or [])
    fixtures = [p.resolve() for p in sorted(args.tests_dir.glob('*.json'))
                if (args.include_init or p.name != 'init_test.json')
                and (not selected or p.name in selected or p.stem in selected)]
    if (args.resume_state or args.warm_start) and len(fixtures) != 1:
        parser.error('A warm start or exact resume must select exactly one scenario')
    if not fixtures:
        parser.error('No remaining scenarios selected')
    matched = {value for value in selected if any(value in (p.name, p.stem) for p in fixtures)}
    if matched != selected:
        parser.error('Unknown scenarios: ' + ', '.join(sorted(selected - matched)))
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=False)
    results = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=min(args.jobs, len(fixtures))) as pool:
        futures = {pool.submit(run_case, executable, p, output / p.stem, args.seconds, args.seed, args.check_only, args.warm_start, args.deadline_epoch, args.cache_from, args.resume_state): p
                   for p in fixtures}
        for future in concurrent.futures.as_completed(futures):
            p = futures[future]
            try:
                results.append(future.result())
            except Exception as error:
                results.append(dict(scenario=p.name, passed=False, stop_reason='setup_error', error=repr(error)))
            write_json(output / 'summary.json', sorted(results, key=lambda result: result['scenario']))
    return 0 if all(result.get('passed') or args.check_only and result.get('baseline') for result in results) else 2


if __name__ == '__main__':
    raise SystemExit(main())
