"""Rerun Round 7 with resumable exact brackets and replayable witnesses."""

import argparse
from contextlib import ExitStack
import gzip
import json
import os
from pathlib import Path
import struct
from time import monotonic

from codex_spin_round7 import (
    FIXED, QUOTIENT, binomial_floors, cross_check, fmpz_poly, np, propose,
)


SHARDS = ((0, 3333), (3334, 6666), (6667, 10000))
LOG_DIR = Path(os.environ.get("SPIN_PREFIX_DIR", Path(__file__).resolve().parent.parent / "outputs" / "prefix"))


def paths(first, last):
    stem = LOG_DIR / f"prefix_{first:05d}_{last:05d}"
    return stem.with_suffix(".json"), stem.with_suffix(".u64le.gz")


def weights_at(n, c):
    return [
        (6 * (n - i) + 3) * c[3 * i] * c[3 * (n - i) + 1] // FIXED
        for i in range(n + 1)
    ]


def enclose(n, weights, kernel, candidate):
    assert len(candidate) == n + 1 and min(candidate) > 0
    weighted = fmpz_poly([v * x for v, x in zip(weights, candidate)])
    convolution = (fmpz_poly(kernel) * weighted).coeffs()
    radius = FIXED * (1 + (6 * n + 3) * (3 * n + 2)) * sum(candidate)
    lower, upper = QUOTIENT, 0
    for i, x in enumerate(candidate):
        numerator = int(convolution[2 * n - i])
        denominator = FIXED**2 * x
        lower = min(lower, (numerator - radius) * QUOTIENT // denominator)
        upper = max(upper, -((-(numerator + radius) * QUOTIENT) // denominator))
    assert 0 < lower <= upper < QUOTIENT, (n, lower, upper)
    if n <= 24:
        cross_check(n, candidate, convolution, weights, kernel, lower, upper)
    return lower, upper


def checkpoint(path, witness, state, pending, start):
    if not pending:
        return
    with witness.open("ab") as raw:
        with gzip.GzipFile(filename="", mode="wb", fileobj=raw, compresslevel=1, mtime=0) as out:
            out.write(pending)
        raw.flush()
        os.fsync(raw.fileno())
        state["witness_bytes"] = raw.tell()
    state["active_seconds"] = round(state["active_seconds"] + monotonic() - start, 3)
    temporary = path.with_suffix(".tmp")
    with temporary.open("w") as out:
        out.write(json.dumps(state, separators=(",", ":")) + "\n")
        out.flush()
        os.fsync(out.fileno())
    temporary.replace(path)
    pending.clear()
    print(f"{state['first']}-{state['last']}: certified through {state['rows'][-1][0]}", flush=True)


def run(first, last):
    assert 0 <= first <= last
    LOG_DIR.mkdir(exist_ok=True)
    path, witness = paths(first, last)
    if path.exists():
        state = json.loads(path.read_text())
        assert (state["first"], state["last"], state["sigma_denominator"]) == (first, last, QUOTIENT)
    else:
        state = dict(first=first, last=last, sigma_denominator=QUOTIENT,
                     witness_bytes=0, active_seconds=0, rows=[])
    rows = state["rows"]
    assert [row[0] for row in rows] == list(range(first, first + len(rows)))
    with witness.open("a+b") as raw:
        assert raw.tell() >= state["witness_bytes"]
        raw.truncate(state["witness_bytes"])

    c = binomial_floors(3 * last + 1)
    kernels = [FIXED // (6 * d + 3) for d in range(-last, last + 1)]
    next_n = first + len(rows)
    previous = np.ones(next_n)
    if rows and next_n <= last:
        with gzip.open(witness, "rb") as source:
            skip = 4 * ((next_n - 1) * next_n - first * (first + 1))
            source.seek(skip)
            candidate = struct.unpack(f"<{next_n}Q", source.read(8 * next_n))
        previous = np.asarray(candidate) * np.sqrt(
            np.asarray(weights_at(next_n - 1, c), dtype=np.float64) / float(FIXED)
        )
    start = monotonic()
    pending = bytearray()
    for n in range(next_n, last + 1):
        weights = weights_at(n, c)
        kernel = kernels[last - n:last + n + 1]
        previous, candidate = propose(n, weights, previous)
        lower, upper = enclose(n, weights, kernel, candidate)
        if rows:
            assert rows[-1][1] > upper, (n, rows[-1], lower, upper)
        elif n == 0:
            assert lower <= QUOTIENT // 2 <= upper
        pending.extend(struct.pack(f"<{n + 1}Q", *candidate))
        rows.append([n, lower, upper])
        if n == last or len(rows) % 128 == 0 or monotonic() - start >= 570:
            checkpoint(path, witness, state, pending, start)
            start = monotonic()


def verify(shards, replay, write_result=False):
    rows = []
    active_seconds = []
    last = shards[-1][1]
    if replay:
        c = binomial_floors(3 * last + 1)
        kernels = [FIXED // (6 * d + 3) for d in range(-last, last + 1)]
    for first, end in shards:
        path, witness = paths(first, end)
        state = json.loads(path.read_text())
        assert (state["first"], state["last"], state["sigma_denominator"]) == (first, end, QUOTIENT)
        assert witness.stat().st_size == state["witness_bytes"]
        assert [row[0] for row in state["rows"]] == list(range(first, end + 1))
        with ExitStack() as stack:
            source = stack.enter_context(gzip.open(witness, "rb")) if replay else None
            for n, lower, upper in state["rows"]:
                assert 0 < lower <= upper < QUOTIENT
                if source is not None:
                    candidate = struct.unpack(f"<{n + 1}Q", source.read(8 * (n + 1)))
                    assert enclose(n, weights_at(n, c), kernels[last - n:last + n + 1],
                                   candidate) == (lower, upper), n
                rows.append((n, lower, upper))
            if source is not None:
                assert source.read(1) == b""
        active_seconds.append(state["active_seconds"])
        print(f"{'Replayed' if replay else 'Read'} {first}-{end} ({state['active_seconds']} active s)",
              flush=True)
    assert [row[0] for row in rows] == list(range(rows[0][0], last + 1))
    if rows[0][0] == 0:
        assert rows[0][1] <= QUOTIENT // 2 <= rows[0][2]
    gaps = [(left[1] - right[2], left[0]) for left, right in zip(rows, rows[1:])]
    minimum, argmin = min(gaps)
    assert minimum > 0, (minimum, argmin)
    width, width_at = max((hi - lo, n) for n, lo, hi in rows)
    result = {
        "first_index": rows[0][0],
        "last_index": last,
        "bracket_count": len(rows),
        "pair_count": len(gaps),
        "score_denominator": 2 * QUOTIENT,
        "minimum_score_gap_numerator": minimum,
        "minimum_score_gap_index": argmin,
        "maximum_score_width_numerator": width,
        "maximum_score_width_index": width_at,
        "shard_join_gaps": [
            [end, rows[end][1] - rows[end + 1][2]] for _, end in shards[:-1]
        ] if shards == SHARDS else [],
    }
    if shards == SHARDS:
        result_path = LOG_DIR / "prefix_result.json"
        if write_result:
            result_path.write_text(json.dumps(result, indent=2) + "\n")
        elif result_path.exists():
            assert json.loads(result_path.read_text()) == result
    print(f"{len(rows)} brackets, {len(gaps)} gaps; score denominator {2 * QUOTIENT}.")
    print(f"Minimum score gap numerator {minimum} at n={argmin}.")
    print(f"Maximum score width numerator {width} at n={width_at}.")
    print(f"Sum of active compute seconds {sum(active_seconds):.3f}.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    action = parser.add_mutually_exclusive_group(required=True)
    action.add_argument("--run", nargs=2, type=int, metavar=("FIRST", "LAST"))
    action.add_argument("--replay", action="store_true")
    action.add_argument("--summarize", action="store_true")
    parser.add_argument("--range", nargs=2, type=int, metavar=("FIRST", "LAST"))
    parser.add_argument("--write-result", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("assertions must be enabled")
    if args.write_result and (not args.summarize or args.range):
        parser.error("--write-result requires a full --summarize")
    if args.run:
        run(*args.run)
    else:
        verify((tuple(args.range),) if args.range else SHARDS, args.replay, args.write_result)
