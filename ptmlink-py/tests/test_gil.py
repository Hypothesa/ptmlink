"""score() releases the GIL while the core scores.

A worker thread runs score() over 20 000 invented windows. The progress callback records how many times the main
thread has run (its counter) when scoring starts and when it ends. The GIL hand-over is made deterministic: the switch
interval is raised so that a waiting thread never forces the holder to give the GIL up. Then only voluntary releases
hand it over. The main thread sleeps briefly between increments, so it releases the GIL each time. If score() held the
GIL, nothing could run between the two callbacks and the counter would not move; if it is released, the main thread
runs throughout. There are no timing thresholds.
"""

from __future__ import annotations

import sys
import threading
import time

import pytest


def test_main_thread_runs_while_score_is_in_progress(run, window_frame):
    scoring_started = threading.Event()
    finished = threading.Event()
    counter = [0]
    marks: dict[str, int] = {}
    stages: list[dict] = []
    outcome: dict = {}

    def progress(event):
        stages.append(event)
        if event["stage"] != "score":
            return
        if event["done"] == 0:
            marks["start"] = counter[0]
            scoring_started.set()
        elif event["done"] == event["total"]:
            marks["end"] = counter[0]

    def worker():
        try:
            outcome["table"] = run(window_frame, sequences=None, progress=progress)
        except BaseException as exc:  # reported to the test below, never lost in the thread
            outcome["error"] = exc
        finally:
            finished.set()

    old_interval = sys.getswitchinterval()
    sys.setswitchinterval(1000.0)
    thread = threading.Thread(target=worker, name="ptmlink-score")
    try:
        thread.start()
        assert scoring_started.wait(timeout=120), "the scoring stage was never reported"
        while not finished.is_set():
            counter[0] += 1
            time.sleep(0.0001)  # a voluntary release of the GIL, so the worker can run its callbacks
    finally:
        thread.join(timeout=120)
        sys.setswitchinterval(old_interval)

    assert "error" not in outcome, outcome.get("error")
    assert "start" in marks and "end" in marks, "the scoring stage did not report its start and end"
    assert marks["end"] - marks["start"] > 0, "the main thread did not run while score() was in progress: the GIL was held"
    table = outcome["table"]
    assert table.num_rows > 0
    score_events = [e for e in stages if e["stage"] == "score"]
    assert score_events[-1]["done"] == score_events[-1]["total"] == len(window_frame)


@pytest.mark.parametrize("threads", [1, 2])
def test_thread_count_does_not_change_the_result(run, window_frame, threads):
    small = window_frame.head(2_000)
    reference = run(small, sequences=None, threads=1)
    assert run(small, sequences=None, threads=threads).equals(reference)
