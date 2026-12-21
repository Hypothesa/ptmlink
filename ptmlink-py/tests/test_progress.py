"""The progress callback: its events, and what a raising callback (or Ctrl-C) does to the run."""

from __future__ import annotations

import pytest

import ptmlink


def collect(run, **kwargs):
    events: list[dict] = []
    table = run(progress=events.append, **kwargs)
    return table, events


def test_progress_events_are_dicts_with_stage_done_total(run):
    _, events = collect(run)
    assert events, "the callback is called at least once"
    for event in events:
        assert set(event) == {"stage", "done", "total"}
        assert isinstance(event["stage"], str) and event["stage"]
        assert isinstance(event["done"], int)
        assert event["total"] is None or isinstance(event["total"], int)


def test_done_is_monotone_within_each_stage(run):
    _, events = collect(run)
    last: dict[str, int] = {}
    for event in events:
        stage = event["stage"]
        assert event["done"] >= last.get(stage, 0), stage
        last[stage] = event["done"]
        if event["total"] is not None:
            assert event["done"] <= event["total"], stage


def test_score_stage_reports_start_and_finish(run):
    _, events = collect(run)
    score = [e for e in events if e["stage"] == "score"]
    assert score[0]["done"] == 0
    assert score[-1]["done"] == score[-1]["total"] == 5  # the five usable sites of the fixture


def test_progress_does_not_change_the_result(run):
    plain = run()
    with_progress, _ = collect(run)
    assert with_progress.equals(plain)


def test_callback_exception_stops_the_run_and_propagates(run, tmp_path):
    def boom(event):
        raise RuntimeError("stop here")

    out = tmp_path / "bundle"
    with pytest.raises(RuntimeError, match="stop here"):
        run(progress=boom, out=out)
    assert not (out / "manifest.json").exists()


def test_callback_exception_writes_no_manifest_even_for_later_stages(run, tmp_path):
    seen = []

    def stop_on_score(event):
        seen.append(event["stage"])
        if event["stage"] == "score":
            raise ValueError("halt")

    out = tmp_path / "bundle"
    with pytest.raises(ValueError, match="halt"):
        run(progress=stop_on_score, out=out)
    assert seen and seen[-1] == "score"
    assert not (out / "manifest.json").exists()


def test_a_run_after_a_cancelled_one_is_unaffected(run):
    def boom(event):
        raise RuntimeError("once")

    with pytest.raises(RuntimeError):
        run(progress=boom)
    assert run().num_rows == 14
