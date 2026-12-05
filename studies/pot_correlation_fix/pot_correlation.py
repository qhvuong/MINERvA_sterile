"""POT-factor replacement; no ROOT dependency and no RNG regeneration."""
import csv
import hashlib
import math
from pathlib import Path


def read_pulls(path, column, n_universes):
    path = Path(path)
    if n_universes <= 0:
        raise ValueError('n_universes must be positive')
    result = [None] * n_universes
    with path.open(newline='') as stream:
        reader = csv.DictReader(stream)
        if not reader.fieldnames or not {'universe', column}.issubset(reader.fieldnames):
            raise ValueError(f'{path}: require exact columns universe and {column}')
        if len(reader.fieldnames) != len(set(reader.fieldnames)):
            raise ValueError(f'{path}: duplicate column names')
        for row in reader:
            u = int(row['universe'])
            if not 0 <= u < n_universes:
                raise ValueError(f'{path}: universe {u} outside requested range')
            if result[u] is not None:
                raise ValueError(f'{path}: duplicate universe {u}')
            value = float(row[column])
            if not math.isfinite(value):
                raise ValueError(f'{path}: nonfinite pull at universe {u}')
            result[u] = value
    missing = [u for u, value in enumerate(result) if value is None]
    if missing:
        raise ValueError(f'{path}: missing universes {missing[:10]}')
    return result


def pot_factors(pulls, response):
    if not math.isfinite(response):
        raise ValueError('Response must be finite')
    factors = [1.0 + response * z for z in pulls]
    if any(not math.isfinite(x) or x <= 1.e-12 for x in factors):
        raise ValueError('POT factors must be finite and positive; inspect response/CSV')
    return factors


def replacement_factors(source_pulls, target_pulls, offset,
                        source_response, target_response):
    """Return p_target[u]/p_source[(u+offset)%N], INCLUDING offset zero.

    The source table must describe the POT factor actually embedded in the
    BeamFocus source. Target pulls are the common ME sequence. This does not
    change the non-POT BeamFocus ordering or the PPFX ordering.
    """
    n = len(source_pulls)
    if not n or len(target_pulls) != n:
        raise ValueError('Source and target tables must have equal nonzero length')
    source = pot_factors(source_pulls, source_response)
    target = pot_factors(target_pulls, target_response)
    return [target[u] / source[(u + offset) % n] for u in range(n)]


def csv_record(path, column, response):
    path = Path(path).resolve()
    return dict(path=str(path), column=column, response=response,
                sha256=hashlib.sha256(path.read_bytes()).hexdigest())
