"""Warnings of analyses that run at the same time stay apart, and the
caller's warning filters keep applying in a run and in a sweep (#211)."""

from __future__ import annotations

import threading
import warnings
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pytest

from bvidfe.analysis import AnalysisConfig, BvidAnalysis
from bvidfe.core.geometry import ImpactorGeometry, PanelGeometry
from bvidfe.impact.mapping import DPACapClipWarning, ImpactEvent, SmallMassQuasiStaticWarning
from bvidfe.sweep.parametric_sweep import sweep_energies

LAYUP = [0, 45, -45, 90, 90, -45, 45, 0]


def _cfg(energy_J=10.0, **kw) -> AnalysisConfig:
    defaults = dict(
        material="IM7/8552",
        layup_deg=LAYUP,
        ply_thickness_mm=0.152,
        panel=PanelGeometry(150, 100),
        impact=ImpactEvent(energy_J=energy_J),
    )
    defaults.update(kw)
    return AnalysisConfig(**defaults)


@pytest.fixture
def ignored():
    """The caller ignores every warning; checks that a test leaves the
    process-wide warnings state as it found it."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        filters, entries, show = warnings.filters, list(warnings.filters), warnings.showwarning
        yield
        assert warnings.filters is filters and list(filters) == entries
        assert warnings.showwarning is show


# ---------------------------------------------------------------- threads


def test_thread_pool_runs_keep_their_own_warnings(ignored):
    """The reproduction of #211: alone, 10 J warns of nothing and 200 J of
    two things."""
    alone = {E: BvidAnalysis(_cfg(E)).run().warnings for E in (10.0, 200.0)}
    assert alone[10.0] == [] and len(alone[200.0]) == 2
    energies = [10.0, 200.0] * 60
    with ThreadPoolExecutor(4) as pool:
        got = list(pool.map(lambda E: BvidAnalysis(_cfg(E)).run().warnings, energies))
    wrong = [E for E, w in zip(energies, got) if w != alone[E]]
    assert not wrong, f"{len(wrong)} of {len(energies)} runs"


class _Interleaved(BvidAnalysis):
    """A run that warns (through ``warnings.warn``, as SciPy or user code
    does) before and after every other run of ``barrier`` has done so."""

    def __init__(self, config, name, barrier):
        super().__init__(config)
        self.name, self.barrier = name, barrier

    def _run(self):
        for step in range(3):
            self.barrier.wait(10)
            warnings.warn(f"{self.name} step {step}")
        result = super()._run()
        self.barrier.wait(10)
        return result


def test_overlapping_runs_record_warnings_from_any_code(ignored):
    barrier = threading.Barrier(3)
    with ThreadPoolExecutor(3) as pool:
        results = list(
            pool.map(lambda n: _Interleaved(_cfg(200.0), n, barrier).run(), ["a", "b", "c"])
        )
    for name, r in zip("abc", results):
        assert r.warnings[:3] == [f"UserWarning: {name} step {i}" for i in range(3)]
        assert [w.split(":")[0] for w in r.warnings[3:]] == ["DPACapClipWarning", "UserWarning"]


class _Handshake(BvidAnalysis):
    """A run that sets ``started`` and waits for ``go`` before its work."""

    def __init__(self, config):
        super().__init__(config)
        self.started, self.go = threading.Event(), threading.Event()

    def _run(self):
        self.started.set()
        assert self.go.wait(10)
        return super()._run()


def test_another_threads_filters_apply_to_it_during_a_run(ignored):
    """A warning of a thread that runs no analysis is neither recorded in
    another thread's run nor taken away from its own filters."""
    analysis = _Handshake(_cfg(200.0))
    warnings.simplefilter("error", RuntimeWarning)
    with ThreadPoolExecutor(1) as pool:
        future = pool.submit(analysis.run)
        assert analysis.started.wait(10)
        try:
            warnings.warn("not from the run")  # ignored
            with pytest.raises(RuntimeWarning):
                warnings.warn("not from the run", RuntimeWarning)
        finally:
            analysis.go.set()
        r = future.result()
    warnings.filters.remove(("error", None, RuntimeWarning, None, 0))
    assert len(r.warnings) == 2
    assert not any("not from the run" in w for w in r.warnings)


@pytest.mark.parametrize("enter_first", [True, False])
def test_another_threads_catch_warnings_hides_nothing(ignored, enter_first):
    """The app computes its impact preview under ``catch_warnings()`` +
    ``simplefilter("ignore")``, so another session's block can begin or end
    in the middle of a run."""
    alone = BvidAnalysis(_cfg(200.0)).run().warnings
    analysis = _Handshake(_cfg(200.0))
    block = warnings.catch_warnings()
    with ThreadPoolExecutor(1) as pool:
        if enter_first:
            block.__enter__()
        future = pool.submit(analysis.run)
        assert analysis.started.wait(10)
        if enter_first:
            block.__exit__(None, None, None)
        else:
            block.__enter__()
            warnings.simplefilter("ignore")
        analysis.go.set()
        r = future.result()
        if not enter_first:
            block.__exit__(None, None, None)
    assert r.warnings == alone
    # The block that ended last put back the hook it found, the run's: it
    # passes warnings on, and the next run removes it (see the fixture).
    BvidAnalysis(_cfg()).run()


# ------------------------------------------- the caller's filters, one thread


def test_run_records_every_source_in_the_order_issued(ignored):
    class Mixed(BvidAnalysis):
        def _run(self):
            warnings.warn("before")
            np.log(np.array([0.0]))  # a RuntimeWarning, not recorded in the result
            result = super()._run()
            warnings.warn("after")
            warnings.warn("after")
            return result

    got = Mixed(_cfg(200.0)).run().warnings
    assert got == ["UserWarning: before", *BvidAnalysis(_cfg(200.0)).run().warnings] + [
        "UserWarning: after"
    ]


def test_run_reports_the_callers_line():
    """``stacklevel`` still points outside the library's own frames."""
    cfg = _cfg(200.0, impact=ImpactEvent(200.0, mass_kg=0.01))
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        BvidAnalysis(cfg).run()
    assert [w.category for w in caught] == [
        SmallMassQuasiStaticWarning,
        DPACapClipWarning,
        UserWarning,
    ]
    assert caught[0].filename.endswith("bvid.py")  # the caller of impact_to_damage
    assert caught[2].filename.endswith("mapping.py")  # the caller of distribute_damage


def test_default_filter_shows_each_run_once_per_location():
    class Twice(BvidAnalysis):
        def _run(self):
            for _ in range(2):
                warnings.warn("same text")
            return super()._run()

    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("default")
        for _ in range(2):
            Twice(_cfg()).run()
    assert [str(w.message) for w in caught] == ["same text"] * 2  # one per run


SMALL = dict(panel=PanelGeometry(40, 30))


def test_sweep_obeys_an_ignore_filter():
    with warnings.catch_warnings(record=True) as shown:
        warnings.simplefilter("ignore")
        sweep_energies(_cfg(**SMALL), [80, 100])
        sweep_energies(_cfg(), [5, -1], on_error="warn")
    assert shown == []


def test_sweep_obeys_an_error_filter():
    with warnings.catch_warnings():
        warnings.simplefilter("error", DPACapClipWarning)
        with pytest.raises(DPACapClipWarning):
            sweep_energies(_cfg(**SMALL), [80, 100])
        # Every point that warns fails, not only the first.
        df = sweep_energies(_cfg(), [130, 5, 200], on_error="skip")
    assert df["error"].str.startswith("DPACapClipWarning").tolist()[::2] == [True, True]
    assert df["error"].isna().tolist() == [False, True, False]


@pytest.mark.parametrize("action", ["always", "default"])
def test_sweep_shows_each_impact_category_once(action):
    """...and every other warning at every point, as before."""
    cfg = _cfg(impact=ImpactEvent(200.0, ImpactorGeometry(), mass_kg=0.01))
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter(action)
        sweep_energies(cfg, [200, 300, 400])
        warnings.warn("after the sweep")
    names = [w.category.__name__ for w in caught]
    assert names.count("SmallMassQuasiStaticWarning") == 1
    assert names.count("DPACapClipWarning") == 1
    assert sum("does not fit" in str(w.message) for w in caught) == 3
    assert str(caught[-1].message) == "after the sweep"


def test_sweep_in_another_thread_leaves_the_callers_filters_alone(ignored):
    entered, go = threading.Event(), threading.Event()

    def _progress(i, n):
        entered.set()
        assert go.wait(10)

    with ThreadPoolExecutor(1) as pool:
        future = pool.submit(sweep_energies, _cfg(), [5, 10], progress_callback=_progress)
        assert entered.wait(10)
        try:
            assert warnings.filters[0] == ("ignore", None, Warning, None, 0)
        finally:
            go.set()
        future.result()
