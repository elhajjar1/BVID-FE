"""Streamlit ``app.py`` importability smoke test.

A typo or broken import in ``app.py`` is invisible to the rest of the
test suite — nothing in ``tests/`` imports the file — so the failure
only surfaces when someone visits the deployed Streamlit URL. This
module imports ``app`` from the repository root and fails fast if that
fails.

The test sets ``STREAMLIT_BROWSER_GATHER_USAGE_STATS=false`` so the
import does not attempt any usage-stat network handshake. ``app.py``
runs Streamlit API calls at module top level (``st.set_page_config``,
``st.title``, sidebar widgets); these are tolerated by Streamlit in
"bare mode" (just a noisy warning) and do not raise.

If Streamlit is somehow unavailable in the runtime environment the test
is skipped rather than errored — the package depends on ``streamlit>=1.51``
but defensive skipping keeps this smoke test useful in stripped-down
environments.
"""

from __future__ import annotations

import importlib
import json
import logging
import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]


streamlit = pytest.importorskip("streamlit", reason="streamlit not installed")


def test_app_module_imports(monkeypatch: pytest.MonkeyPatch) -> None:
    """``import app`` must succeed without raising.

    Catches typos in import statements, syntax errors, and breakage in
    any module ``app.py`` pulls in at import time (``bvidfe.analysis``,
    ``bvidfe.viz``, ``bvidfe.sweep``, ...).
    """
    monkeypatch.setenv("STREAMLIT_BROWSER_GATHER_USAGE_STATS", "false")
    # Telemetry off too — belt-and-braces for offline CI environments.
    monkeypatch.setenv("STREAMLIT_BROWSER_SERVER_ADDRESS", "localhost")

    # Make the repo root importable so ``import app`` resolves to
    # ``<repo>/app.py``. The repo is src-layout, so the root is not
    # automatically on sys.path the way ``src/`` is.
    monkeypatch.syspath_prepend(str(REPO_ROOT))

    # Force a fresh import — otherwise a previously cached module would
    # mask an import-time regression introduced after pytest started.
    sys.modules.pop("app", None)

    app_module = importlib.import_module("app")

    # Spot-check a couple of public names that the Streamlit page relies
    # on; if app.py is imported but its globals never got built, those
    # assertions catch a half-initialised module (e.g. early ``return``).
    assert hasattr(app_module, "MATERIAL_NAMES"), "app.py did not finish initialising"
    assert app_module.MATERIAL_NAMES, "MATERIAL_NAMES should not be empty"
    assert hasattr(app_module, "_parse_layup"), "expected _parse_layup helper in app.py"


def _import_app(monkeypatch: pytest.MonkeyPatch):
    monkeypatch.setenv("STREAMLIT_BROWSER_GATHER_USAGE_STATS", "false")
    monkeypatch.syspath_prepend(str(REPO_ROOT))
    return importlib.import_module("app")


@pytest.mark.parametrize("thickness", [0.152, [0.1, 0.1, 0.2, 0.2, 0.2, 0.2, 0.1, 0.1]])
def test_config_from_dict_round_trips_ply_thickness(monkeypatch, thickness) -> None:
    """``_config_from_dict`` used to call ``float()`` on ``ply_thickness_mm``
    and so rejected per-ply thickness lists."""
    app_module = _import_app(monkeypatch)
    d = {
        "material": "IM7/8552",
        "layup_deg": [0, 45, -45, 90, 90, -45, 45, 0],
        "ply_thickness_mm": thickness,
        "panel": {"Lx_mm": 150.0, "Ly_mm": 100.0, "boundary": "simply_supported"},
        "loading": "compression",
        "tier": "empirical",
        "impact": {
            "energy_J": 20.0,
            "impactor": {"diameter_mm": 16.0, "shape": "hemispherical"},
            "mass_kg": 5.5,
            "location_xy_mm": None,
        },
        "damage": None,
    }
    cfg = app_module._config_from_dict(d)
    assert cfg.ply_thickness_mm == thickness
    assert cfg.impact.location_xy_mm is None
    assert "mm" in app_module._format_ply_thickness(cfg.ply_thickness_mm)


def test_app_does_not_use_deprecated_use_container_width() -> None:
    """Streamlit deprecated ``use_container_width`` (removal after 2025-12-31);
    ``app.py`` must use ``width="stretch"`` / ``width="content"`` instead.
    A static check, because ``st.button`` / ``st.download_button`` accept the
    old argument without logging a warning, so the run test below misses them."""
    source = (REPO_ROOT / "app.py").read_text(encoding="utf-8")
    hits = [i for i, line in enumerate(source.splitlines(), 1) if "use_container_width" in line]
    assert not hits, f"app.py uses deprecated use_container_width on line(s) {hits}"


class _RecordHandler(logging.Handler):
    def __init__(self) -> None:
        super().__init__(level=logging.WARNING)
        self.records: list[logging.LogRecord] = []

    def emit(self, record: logging.LogRecord) -> None:
        self.records.append(record)


def test_app_run_emits_no_streamlit_deprecation_warnings(monkeypatch) -> None:
    """Run the page headless on its defaults (empirical tier), click
    "Run analysis", and check that nothing raised and that Streamlit logged
    no deprecation warning. Streamlit routes those through the
    ``streamlit.deprecation_util`` logger, which does not propagate."""
    from streamlit.testing.v1 import AppTest

    monkeypatch.setenv("STREAMLIT_BROWSER_GATHER_USAGE_STATS", "false")
    handler = _RecordHandler()
    logger = logging.getLogger("streamlit.deprecation_util")
    logger.addHandler(handler)
    try:
        at = AppTest.from_file(str(REPO_ROOT / "app.py"), default_timeout=120).run()
        assert not at.exception, [e.value for e in at.exception]
        (run_button,) = [b for b in at.button if b.label == "Run analysis"]
        run_button.click().run()
        assert not at.exception, [e.value for e in at.exception]
    finally:
        logger.removeHandler(handler)
    deprecations = [r.getMessage() for r in handler.records]
    assert not deprecations, deprecations
    # The run actually produced results (not just an idle page).
    assert any(m.label == "Knockdown" for m in at.metric)


# ---------------------------------------------------------------------------
# Share-link values and Expert-mode state (#171)
# ---------------------------------------------------------------------------


def _app_test(query: dict | None = None):
    """A fresh headless run of the page, with ``query`` as the URL parameters."""
    from streamlit.testing.v1 import AppTest

    at = AppTest.from_file(str(REPO_ROOT / "app.py"), default_timeout=120)
    for k, v in (query or {}).items():
        at.query_params[k] = v
    return at.run()


def _no_exception(at) -> None:
    assert not at.exception, [e.value for e in at.exception]


def _run_analysis(at):
    (run_button,) = [b for b in at.button if b.label == "Run analysis"]
    return run_button.click().run()


@pytest.fixture
def _no_stats(monkeypatch):
    monkeypatch.setenv("STREAMLIT_BROWSER_GATHER_USAGE_STATS", "false")


def test_url_nan_energy_renders_with_warning_not_traceback(_no_stats) -> None:
    """``?E=nan`` used to turn the whole page into a ``ValueError``
    traceback from ``ImpactEvent``; the value is dropped and reported."""
    at = _app_test({"E": "nan"})
    _no_exception(at)
    assert any("E=nan" in w.value and "not finite" in w.value for w in at.warning)
    assert at.number_input(key="energy_J").value == 30.0


@pytest.mark.parametrize(
    "query", [{"E": "500"}, {"E": "-3"}, {"E": "abc"}, {"lx": "5"}, {"lx": "inf"}]
)
def test_url_out_of_range_value_warns_and_keeps_default(_no_stats, query) -> None:
    """An out-of-bounds value used to be silently replaced by the widget's
    minimum (0.1 J, 10 mm); it is now dropped with a warning naming it."""
    at = _app_test(query)
    _no_exception(at)
    ((key, value),) = query.items()
    assert any(f"{key}={value}" in w.value for w in at.warning), [w.value for w in at.warning]
    assert at.number_input(key="energy_J").value == 30.0
    assert at.number_input(key="Lx_mm").value == 150.0


def test_url_location_outside_panel_is_dropped(_no_stats) -> None:
    at = _app_test({"x0": "500", "y0": "30"})
    _no_exception(at)
    assert any("x0=500" in w.value for w in at.warning)
    # The valid y0 still moves the impact off the centre.
    assert at.session_state["loc_centre"] is False
    assert at.session_state["loc_y_mm"] == 30.0


def test_invalid_impact_event_shows_error_not_exception(_no_stats, monkeypatch) -> None:
    """The sidebar's ``ImpactEvent`` construction is guarded: a rejection
    is an ``st.error`` and the Run button reports an incomplete config."""
    import bvidfe.impact.mapping as mapping

    def _reject(*args, **kwargs):
        raise ValueError("ImpactEvent.energy_J must be finite (got nan)")

    monkeypatch.setattr(mapping, "ImpactEvent", _reject)
    at = _app_test()
    _no_exception(at)
    assert any("Invalid impact event" in e.value for e in at.error)
    at = _run_analysis(at)
    _no_exception(at)
    assert any("Configuration is incomplete" in e.value for e in at.error)


def test_state_bounds_match_widget_bounds(monkeypatch) -> None:
    """``_STATE_BOUNDS`` must reject exactly what each widget would."""
    app_module = _import_app(monkeypatch)
    at = _app_test({"t": "fe3d"})  # the tier that shows the mesh inputs
    at.toggle(key="expert_mode").set_value(True).run()
    _no_exception(at)
    for key, (lo, hi) in app_module._STATE_BOUNDS.items():
        widget = at.number_input(key=key)
        assert (widget.min, widget.max) == (lo, hi), key


def test_expert_values_survive_expert_mode_toggle(_no_stats) -> None:
    """The Expert-mode widgets had no ``key``: switching Expert mode off and
    on reset them to their literals. They now keep their values, and apply
    while Expert mode is off."""
    at = _app_test()
    at.toggle(key="expert_mode").set_value(True).run()
    at.number_input(key="ply_thickness_mm").set_value(0.188).run()
    at.selectbox(key="boundary").set_value("clamped").run()
    at.selectbox(key="impactor_shape").set_value("flat").run()
    at.number_input(key="mass_kg").set_value(2.0).run()
    at.checkbox(key="loc_centre").uncheck().run()
    at.number_input(key="loc_x_mm").set_value(40.0).run()
    at.number_input(key="loc_y_mm").set_value(30.0).run()
    _no_exception(at)

    at.toggle(key="expert_mode").set_value(False).run()
    _no_exception(at)
    assert any("Expert-mode settings in effect" in c.value for c in at.caption)
    at = _run_analysis(at)
    _no_exception(at)
    cfg = at.session_state["last_result"]["config"]
    assert cfg.ply_thickness_mm == 0.188
    assert cfg.panel.boundary == "clamped"
    assert cfg.impact.impactor.shape == "flat"
    assert cfg.impact.mass_kg == 2.0
    assert cfg.impact.location_xy_mm == (40.0, 30.0)

    at.toggle(key="expert_mode").set_value(True).run()
    _no_exception(at)
    assert at.number_input(key="ply_thickness_mm").value == 0.188
    assert at.selectbox(key="boundary").value == "clamped"
    assert at.selectbox(key="impactor_shape").value == "flat"
    assert at.number_input(key="mass_kg").value == 2.0
    assert at.checkbox(key="loc_centre").value is False
    assert at.number_input(key="loc_x_mm").value == 40.0
    assert at.number_input(key="loc_y_mm").value == 30.0


def test_url_round_trip_includes_expert_keys(_no_stats) -> None:
    """A link carrying the Expert-mode keys hydrates them, and the page
    writes them back so the link it shows reproduces the same analysis."""
    query = {
        "E": "12",
        "tp": "0.188",
        "bc": "clamped",
        "sh": "conical",
        "m": "2.5",
        "x0": "60",
        "y0": "40",
    }
    at = _app_test(query)
    _no_exception(at)
    assert not [w.value for w in at.warning if "shared link" in w.value]
    for k, v in query.items():
        assert at.query_params[k] == v, (k, at.query_params[k])
    assert at.session_state["ply_thickness_mm"] == 0.188
    assert at.session_state["boundary"] == "clamped"
    assert at.session_state["impactor_shape"] == "conical"
    assert at.session_state["mass_kg"] == 2.5
    assert at.session_state["loc_centre"] is False
    assert (at.session_state["loc_x_mm"], at.session_state["loc_y_mm"]) == (60.0, 40.0)


def test_url_centre_impact_omits_location_keys(_no_stats) -> None:
    at = _app_test()
    _no_exception(at)
    for k in ("tp", "bc", "sh", "m"):
        assert k in at.query_params
    assert "x0" not in at.query_params and "y0" not in at.query_params


def test_centre_impact_passes_location_none(_no_stats) -> None:
    """*Centre of panel* runs ``location_xy_mm=None`` (the library's panel
    centre, #171), not explicit centre coordinates."""
    at = _run_analysis(_app_test())
    _no_exception(at)
    payload = at.session_state["last_result"]
    assert payload["config"].impact.location_xy_mm is None
    assert payload["config_dict"]["impact"]["location_xy_mm"] is None


def test_off_centre_corner_point_is_an_error_not_a_centre_run(_no_stats) -> None:
    """An off-centre point at the corner ``(0, 0)`` is not inside the panel.
    The library still reads ``(0, 0)`` as the deprecated centre sentinel, so
    the page must not pass it on: it is an error and the run is blocked."""
    at = _app_test({"x0": "0", "y0": "0"})
    _no_exception(at)
    assert at.session_state["loc_centre"] is False
    assert any("corner" in e.value and "inside the panel" in e.value for e in at.error), [
        e.value for e in at.error
    ]
    at = _run_analysis(at)
    _no_exception(at)
    assert at.session_state["last_result"] is None
    assert any("Configuration is incomplete" in e.value for e in at.error)


def test_presets_reset_expert_values(monkeypatch) -> None:
    app_module = _import_app(monkeypatch)
    for name, preset in app_module.PRESETS.items():
        if name == app_module.PRESET_CUSTOM:
            continue
        for k, v in {**app_module._EXPERT_DEFAULTS, **app_module._MESH_DEFAULTS}.items():
            assert preset[k] == v, (name, k)


def test_onset_preview_error_is_a_caption(_no_stats) -> None:
    """An impact point on the panel edge cannot be analysed; the preview
    used to vanish silently and now says why."""
    at = _app_test({"x0": "75", "y0": "0"})
    _no_exception(at)
    assert any(
        c.value.startswith("Onset preview unavailable") and "inside the panel" in c.value
        for c in at.caption
    ), [c.value for c in at.caption]


@pytest.mark.parametrize("base_E", [0.1, 1.0, 1.25, 20.0, 200.0])
def test_knockdown_curve_energies_ascend(monkeypatch, base_E) -> None:
    app_module = _import_app(monkeypatch)
    grid = app_module._knockdown_curve_energies(base_E)
    assert len(grid) == 7
    assert all(b > a for a, b in zip(grid, grid[1:]))
    assert grid[0] > 0
    assert grid[0] <= base_E <= grid[-1]


def test_knockdown_curve_tab_low_energy_and_run_tier(_no_stats) -> None:
    """At E = 0.1 J the curve grid used to run 1 J -> 0.2 J (descending),
    and the curve was always empirical. It now defaults to the run's tier."""
    at = _app_test({"E": "0.1", "t": "semi_analytical"})
    at = _run_analysis(at)
    _no_exception(at)
    (curve_tier,) = [s for s in at.selectbox if s.label == "Tier for curve"]
    assert curve_tier.value == "semi_analytical"
    curves = [d.value for d in at.dataframe if "energy_J" in d.value.columns]
    assert curves, "no knockdown-curve table rendered"
    energies = curves[0]["energy_J"].tolist()
    assert len(energies) == 7
    assert all(b > a for a, b in zip(energies, energies[1:]))
    assert set(curves[0]["tier_used"]) == {"semi_analytical"}


@pytest.mark.parametrize("tier", ["empirical", "fe3d"])
def test_summary_shows_the_stiffness(_no_stats, monkeypatch, tier) -> None:
    """Issue #114: the Summary tab shows E11 / E22 / G12, fe3d's E11 as a
    residual with its knockdown and the rest as the pristine CLT value.
    fe3d's solves are replaced by fakes (E11 knockdown 0.8): the app also
    runs a 7-point knockdown curve at the run's tier."""
    from bvidfe.analysis import bvid

    monkeypatch.setattr(
        bvid,
        "fe3d_cai_channels_and_modulus",
        lambda cfg, damage, lam, cap: (None, 100.0, 0.8 if damage.delaminations else 1.0),
    )
    at = _run_analysis(_app_test({"t": tier, "ld": "compression"}))
    _no_exception(at)
    labels = {m.label for m in at.metric}
    result_dict = at.session_state["last_result"]["result_dict"]
    if tier == "fe3d":
        assert result_dict["E11_knockdown"] == pytest.approx(0.8)
        assert "E11 residual" in labels
        assert {"E22 (pristine, CLT)", "G12 (pristine, CLT)"} <= labels
        (e11,) = [m for m in at.metric if m.label == "E11 residual"]
        assert e11.value == f"{result_dict['residual_E11_MPa'] / 1000:.1f} GPa"
    else:
        assert {"E11 (pristine, CLT)", "E22 (pristine, CLT)", "G12 (pristine, CLT)"} <= labels


# ---------------------------------------------------------------------------
# Layup range (#169) and the config / results JSON (#170)
# ---------------------------------------------------------------------------


def test_parse_layup_accepts_any_finite_angle_like_the_cli(monkeypatch) -> None:
    """The app rejected angles outside [-90, 90] while the CLI and
    ``AnalysisConfig`` take any finite angle (used modulo 180 deg)."""
    import bvidfe.cli as cli

    app_module = _import_app(monkeypatch)
    text = "0, 135, -135, 270"
    assert app_module._parse_layup(text) == [0.0, 135.0, -135.0, 270.0]
    assert app_module._parse_layup(text) == cli._parse_layup(text.replace(" ", ""))
    for bad in ("0, nan", "0, inf", "0, -inf"):
        with pytest.raises(ValueError, match="finite"):
            app_module._parse_layup(bad)
    with pytest.raises(ValueError, match="cap"):
        app_module._parse_layup(", ".join(["0"] * (app_module.MAX_PLIES + 1)))


def test_layup_outside_90_runs_in_the_app(_no_stats) -> None:
    layup = [0.0, 135.0, -135.0, 90.0, 90.0, -135.0, 135.0, 0.0]
    at = _app_test({"lay": ",".join(f"{a:g}" for a in layup)})
    _no_exception(at)
    assert not [e.value for e in at.error if "layup" in e.value.lower()]
    at = _run_analysis(at)
    _no_exception(at)
    assert at.session_state["last_result"]["config"].layup_deg == layup


_QI8 = [0.0, 45.0, -45.0, 90.0, 90.0, -45.0, 45.0, 0.0]


def test_config_dict_damage_block_is_the_cscan_layout(monkeypatch) -> None:
    """The app's config dict (the run's cache key and the source of its
    config) wrote the damage block by hand, without ``schema_version``; it
    is ``damage_state_to_dict``, which ``damage_state_from_dict`` reads
    back, and the whole dict loads with ``AnalysisConfig.from_dict``."""
    from bvidfe.analysis import AnalysisConfig
    from bvidfe.core.geometry import PanelGeometry
    from bvidfe.damage.io import SCHEMA_VERSION, damage_state_from_dict
    from bvidfe.damage.state import DamageState, DelaminationEllipse

    app_module = _import_app(monkeypatch)
    damage = DamageState(
        [
            DelaminationEllipse(1, (75.0, 50.0), 20.0, 12.0, 45.0),
            DelaminationEllipse(3, (70.0, 48.0), 25.0, 10.0, -45.0),
        ],
        dent_depth_mm=0.3,
        fiber_break_radius_mm=1.5,
    )
    panel = PanelGeometry(150.0, 100.0)
    d = app_module._config_dict(
        material="IM7/8552",
        layup_deg=_QI8,
        ply_thickness_mm=0.152,
        panel=panel,
        loading="compression",
        tier="empirical",
        impact_event=None,
        damage_state=damage,
        mesh_params=None,
    )
    d = json.loads(json.dumps(d))
    assert d["damage"]["schema_version"] == SCHEMA_VERSION
    assert damage_state_from_dict(d["damage"]) == damage
    cfg = AnalysisConfig.from_dict(d)
    assert (cfg.damage, cfg.panel, cfg.impact) == (damage, panel, None)
    assert app_module._config_from_dict(d) == cfg


def test_config_dict_impact_block_loads(monkeypatch) -> None:
    from bvidfe.analysis import AnalysisConfig, MeshParams
    from bvidfe.core.geometry import ImpactorGeometry, PanelGeometry
    from bvidfe.impact.mapping import ImpactEvent

    app_module = _import_app(monkeypatch)
    impact = ImpactEvent(20.0, ImpactorGeometry(12.7, "conical"), 2.0, (60.0, 40.0))
    kw: dict = dict(
        material="IM7/8552",
        layup_deg=_QI8,
        ply_thickness_mm=[0.152] * 8,
        panel=PanelGeometry(150.0, 100.0, "clamped"),
        loading="tension",
        tier="fe3d",
        impact_event=impact,
        damage_state=None,
        mesh_params=MeshParams(2, 2.5),
    )
    cfg = AnalysisConfig.from_dict(json.loads(json.dumps(app_module._config_dict(**kw))))
    assert cfg == AnalysisConfig(
        material="IM7/8552",
        layup_deg=_QI8,
        ply_thickness_mm=[0.152] * 8,
        panel=kw["panel"],
        loading="tension",
        tier="fe3d",
        impact=impact,
        mesh=MeshParams(2, 2.5),
    )
    centre = app_module._config_dict(**{**kw, "impact_event": ImpactEvent(20.0)})
    assert centre["impact"]["location_xy_mm"] is None
    assert AnalysisConfig.from_dict(json.loads(json.dumps(centre))).impact == ImpactEvent(20.0)


def test_downloaded_results_json_reloads(_no_stats) -> None:
    """The Summary tab's *Download results JSON* (``json.dumps`` of the
    run's ``result_dict``): its ``damage`` reads back with
    ``damage_state_from_dict`` and its ``config_snapshot`` with
    ``AnalysisConfig.from_dict``, giving the analysed damage and config."""
    from bvidfe.analysis import AnalysisConfig
    from bvidfe.damage.io import damage_state_from_dict

    at = _run_analysis(_app_test())
    _no_exception(at)
    payload = at.session_state["last_result"]
    downloaded = json.loads(json.dumps(payload["result_dict"], indent=2))
    assert damage_state_from_dict(downloaded["damage"]) == payload["damage"]
    assert AnalysisConfig.from_dict(downloaded["config_snapshot"]) == payload["config"]
    assert payload["config"] == AnalysisConfig.from_dict(
        json.loads(json.dumps(payload["config_dict"]))
    )


def test_unused_ply_thickness_helper_is_gone(monkeypatch) -> None:
    """``_ply_thickness_from_json`` was unused (``AnalysisConfig.from_dict``
    reads a uniform or per-ply thickness)."""
    assert not hasattr(_import_app(monkeypatch), "_ply_thickness_from_json")


# ---------------------------------------------------------------------------
# fe3d stage log in an st.status block (#110)
# ---------------------------------------------------------------------------

# A small, fast fe3d run: 768 elements, ~3k DOFs at the 5 mm default mesh.
_SMALL_FE3D = {"t": "fe3d", "lx": "60", "ly": "40", "E": "2"}


def _stage_handlers() -> list:
    return [
        h
        for h in logging.getLogger("bvidfe.fe3d").handlers
        if type(h).__name__ == "_StageStatusHandler"
    ]


def test_fe3d_run_shows_its_stage_log_in_a_status_block(_no_stats) -> None:
    streamlit.cache_data.clear()
    at = _run_analysis(_app_test(_SMALL_FE3D))
    _no_exception(at)
    assert not at.error, [e.value for e in at.error]
    assert any(m.label == "Knockdown" for m in at.metric)
    (status,) = at.status
    assert status.label.startswith("fe3d stage log (") and status.label.endswith(" lines)")
    (log,) = status.text
    for line in [
        "fe3d FPF (damaged, ",
        "fe3d FPF (undamaged): mesh build start",
        "element build done",
        "assembly done",
        "BCs done",
        "solve done: direct LU",
        "FPF evaluation done",
        "fe3d buckling",
    ]:
        assert line in log.value, line
    assert not _stage_handlers()

    # Same config again: a cache hit, nothing solved and nothing logged.
    at = _run_analysis(at)
    _no_exception(at)
    (status,) = at.status
    assert "cached result" in status.label
    assert not _stage_handlers()


def test_non_fe3d_run_has_no_status_block(_no_stats) -> None:
    at = _run_analysis(_app_test({"t": "semi_analytical"}))
    _no_exception(at)
    assert not at.status


def test_summary_shows_first_growth_apart_from_the_strength(_no_stats) -> None:
    label = "First delamination growth (not a strength)"
    at = _run_analysis(_app_test({"t": "semi_analytical"}))
    _no_exception(at)
    (metric,) = [m for m in at.metric if m.label == label]
    assert float(metric.value.removesuffix(" MPa")) > 0
    assert "0.53 to 0.88" in metric.help and "no growth is allowed" in metric.help
    at = _run_analysis(_app_test({"t": "empirical"}))
    _no_exception(at)
    assert label not in {m.label for m in at.metric}


def test_fe3d_stage_handler_is_removed_when_the_run_fails(_no_stats, monkeypatch) -> None:
    import bvidfe.analysis.bvid as bvid

    def _fail(*args, **kwargs):
        logging.getLogger("bvidfe.fe3d").info("about to fail")
        raise RuntimeError("solver exploded")

    monkeypatch.setattr(bvid, "fe3d_cai_channels_and_modulus", _fail)
    streamlit.cache_data.clear()
    at = _run_analysis(_app_test({**_SMALL_FE3D, "E": "1.5"}))
    _no_exception(at)
    assert any("solver exploded" in e.value for e in at.error)
    (status,) = at.status
    assert status.proto.state == status.proto.State.ERROR
    assert "about to fail" in status.text[0].value
    assert not _stage_handlers()


def test_stage_handler_updates_the_label_live_for_its_own_thread_only(monkeypatch) -> None:
    """Each INFO line becomes the status label as it is logged; records
    from other threads (other sessions' runs) are ignored."""
    import threading

    app_module = _import_app(monkeypatch)

    class _Status:
        def __init__(self):
            self.labels: list[str] = []

        def update(self, *, label):
            self.labels.append(label)

    status = _Status()
    handler = app_module._StageStatusHandler(status)
    log = logging.getLogger("bvidfe.fe3d.test_stage_handler")
    monkeypatch.setattr(log, "propagate", False)
    log.addHandler(handler)
    log.setLevel(logging.DEBUG)
    try:
        log.info("mesh build start")
        log.debug("not a stage line")
        other = threading.Thread(target=log.info, args=("another session",))
        other.start()
        other.join()
        log.info("solve done: direct LU (0.05s)")
    finally:
        log.removeHandler(handler)
        log.setLevel(logging.NOTSET)
    assert status.labels == ["fe3d: mesh build start", "fe3d: solve done: direct LU (0.05s)"]
    assert [line.split(" ", 1)[1] for line in handler.lines] == [
        "mesh build start",
        "solve done: direct LU (0.05s)",
    ]


# ---------------------------------------------------------------------------
# Biaxial loading: the sigma_y / sigma_x input, URL key ``tr``, Summary,
# ratio sweep and NCR (issue #115)
# ---------------------------------------------------------------------------


def _fake_unsupported_tier(monkeypatch, tier: str) -> None:
    """Make ``tier`` raise ``NotImplementedError`` at a nonzero ratio, as a
    tier without a biaxial model does, whichever tiers support it today."""
    from bvidfe.analysis import BvidAnalysis

    real = BvidAnalysis.run

    def _run(self):
        if self.config.tier == tier and self.config.transverse_stress_ratio != 0:
            raise NotImplementedError(f"transverse_stress_ratio != 0 is not supported by {tier}")
        return real(self)

    monkeypatch.setattr(BvidAnalysis, "run", _run)
    streamlit.cache_data.clear()


def _sweep_tab_select_ratio(at):
    at.radio(key="sweep_kind").set_value("σy/σx ratio (experimental)").run()
    _no_exception(at)
    return at


def _run_ratio_sweep(at):
    (button,) = [b for b in at.button if b.label == "Run ratio sweep"]
    return button.click().run()


def test_default_ratio_is_zero_and_the_app_is_unchanged(_no_stats) -> None:
    """With the default 0: no ``tr`` in the URL, a uniaxial run, no biaxial
    metrics or caveat, and an NCR without a biaxial line."""
    at = _app_test()
    _no_exception(at)
    widget = at.number_input(key="transverse_stress_ratio")
    assert widget.label == "σy/σx (experimental)"
    assert (widget.value, widget.min, widget.max) == (0.0, -1.0, 1.0)
    assert "tr" not in at.query_params
    at = _run_analysis(at)
    _no_exception(at)
    payload = at.session_state["last_result"]
    assert payload["config"].transverse_stress_ratio == 0.0
    assert payload["result_dict"]["biaxial_interaction_factor"] is None
    labels = {m.label for m in at.metric}
    assert "Biaxial interaction factor" not in labels
    assert not [w.value for w in at.warning if "Biaxial" in w.value]
    ncr_md = [md.value for md in at.markdown if "Nonconformance Report" in md.value]
    assert ncr_md and "Biaxial" not in ncr_md[0]


def test_url_tr_runs_a_biaxial_analysis_and_round_trips(_no_stats) -> None:
    from bvidfe.analysis import AnalysisConfig, BvidAnalysis

    at = _app_test({"tr": "0.5", "ld": "tension"})
    _no_exception(at)
    assert not [w.value for w in at.warning if "shared link" in w.value]
    assert at.number_input(key="transverse_stress_ratio").value == 0.5
    assert at.query_params["tr"] == "0.5"
    assert any("experimental, not validated" in c.value for c in at.caption)
    at = _run_analysis(at)
    _no_exception(at)
    payload = at.session_state["last_result"]
    cfg = payload["config"]
    assert (cfg.transverse_stress_ratio, cfg.loading) == (0.5, "tension")
    assert payload["config_dict"]["transverse_stress_ratio"] == 0.5
    expected = BvidAnalysis(AnalysisConfig.from_dict(payload["config_dict"])).run()
    metrics = {m.label: m.value for m in at.metric}
    assert metrics["σy at pristine failure"] == (
        f"{expected.pristine_transverse_stress_MPa:.1f} MPa"
    )
    assert metrics["σy at residual failure"] == (
        f"{expected.residual_transverse_stress_MPa:.1f} MPa"
    )
    assert metrics["Biaxial interaction factor"] == f"{expected.biaxial_interaction_factor:.3f}"
    assert any("σy/σx = +0.50" in w.value and "not validated" in w.value for w in at.warning)
    # The NCR export records the ratio and flags it.
    ncr_md = [md.value for md in at.markdown if "Nonconformance Report" in md.value]
    assert ncr_md and "σy/σx = +0.50 (tension)" in ncr_md[0]
    assert "NOT VALIDATED" in ncr_md[0]


@pytest.mark.parametrize("value", ["1.5", "-2", "nan", "abc"])
def test_url_tr_out_of_range_is_dropped(_no_stats, value) -> None:
    at = _app_test({"tr": value})
    _no_exception(at)
    assert any(f"tr={value}" in w.value for w in at.warning), [w.value for w in at.warning]
    assert at.number_input(key="transverse_stress_ratio").value == 0.0
    assert "tr" not in at.query_params


def test_preset_resets_the_ratio(_no_stats) -> None:
    at = _app_test({"tr": "-0.5"})
    at.selectbox(key="preset_choice").set_value("Empirical quick (IM7/8552 quasi-iso, 20 J)").run()
    _no_exception(at)
    assert at.number_input(key="transverse_stress_ratio").value == 0.0


def test_unsupported_tier_shows_a_message_not_a_traceback(_no_stats, monkeypatch) -> None:
    _fake_unsupported_tier(monkeypatch, "semi_analytical")
    at = _run_analysis(_app_test({"tr": "0.5", "t": "semi_analytical"}))
    _no_exception(at)
    assert at.session_state["last_result"] is None
    (err,) = [e.value for e in at.error if "cannot run this configuration" in e.value]
    assert "semi_analytical" in err and "set σy/σx to 0" in err


def test_ratio_sweep_tab_draws_the_envelope(_no_stats) -> None:
    at = _sweep_tab_select_ratio(_app_test())
    assert any("not validated" in w.value for w in at.warning)
    at.text_input(key="ratio_sweep_text").set_value("-1, 0, 0.5").run()
    at = _run_ratio_sweep(at)
    _no_exception(at)
    assert not at.error, [e.value for e in at.error]
    tables = [d.value for d in at.dataframe if "transverse_stress_ratio" in d.value.columns]
    assert tables, "no ratio-sweep table rendered"
    df = tables[0]
    assert df["loading"].tolist() == ["compression"] * 3 + ["tension"] * 3
    assert df["transverse_stress_ratio"].tolist() == [-1.0, 0.0, 0.5] * 2
    assert df["error"].isna().all()
    assert {"residual_sigma_y_MPa", "pristine_sigma_y_MPa", "biaxial_interaction_factor"} <= set(
        df.columns
    )


def test_ratio_sweep_rejects_bad_ratios(_no_stats) -> None:
    at = _sweep_tab_select_ratio(_app_test())
    at.text_input(key="ratio_sweep_text").set_value("0, 1.5").run()
    at = _run_ratio_sweep(at)
    _no_exception(at)
    assert any("Invalid ratios" in e.value and "between -1 and 1" in e.value for e in at.error)


def test_ratio_sweep_on_an_unsupported_tier_says_so(_no_stats, monkeypatch) -> None:
    _fake_unsupported_tier(monkeypatch, "semi_analytical")
    at = _sweep_tab_select_ratio(_app_test())
    at.selectbox(key="ratio_sweep_tier").set_value("semi_analytical").run()
    at.checkbox(key="ratio_sweep_both").uncheck().run()
    at = _run_ratio_sweep(at)
    _no_exception(at)
    assert any(
        "semi_analytical" in w.value and "cannot run 4 of these point(s)" in w.value
        for w in at.warning
    ), [w.value for w in at.warning]
    tables = [d.value for d in at.dataframe if "transverse_stress_ratio" in d.value.columns]
    df = tables[0]
    assert df.loc[df["transverse_stress_ratio"] == 0.0, "error"].isna().all()
    assert df.loc[df["transverse_stress_ratio"] != 0.0, "error"].notna().all()


def test_ratio_sweep_does_not_need_impact_mode(_no_stats) -> None:
    """The energy sweep needs Impact event mode, the ratio sweep only a
    complete config: with C-scan mode and no file it asks for the inputs."""
    at = _app_test()
    at.radio(key="input_mode").set_value("C-scan inspection").run()
    _no_exception(at)
    at = _sweep_tab_select_ratio(at)
    assert any("Fix the sidebar inputs" in i.value for i in at.info)
    assert not any("require **Impact event** mode" in i.value for i in at.info)


# ---------------------------------------------------------------------------
# Animate tab: scene choice, preview stills, the render and its guards
# ---------------------------------------------------------------------------


def _anim_scene(at, label: str):
    at.radio(key="anim_scene").set_value(label).run()
    _no_exception(at)
    return at


def _click(at, label: str):
    (button,) = [b for b in at.button if b.label == label]
    return button.click().run()


def _tiny_encode(monkeypatch) -> list:
    """Replace the app's encode with a 1 s, 2 fps one; returns the specs it
    was asked for."""
    import bvidfe.viz.anim as anim

    asked: list = []
    real = anim.encode_timeline

    def _encode(tl, path, spec=None, progress=None):
        asked.append(spec)
        return real(tl, path, anim.AnimationSpec(duration_s=1.0, fps=2), progress)

    monkeypatch.setattr(anim, "encode_timeline", _encode)
    return asked


def test_animate_tab_offers_six_scenes(_no_stats) -> None:
    at = _app_test()
    _no_exception(at)
    scene = at.radio(key="anim_scene")
    assert scene.options == [
        "Damage vs impact energy",
        "Exploded delamination stack",
        "fe3d load ramp to first-ply failure",
        "Delamination blister, buckling to growth",
        "Strength by tier, and the mechanism that sets it",
        "Biaxial failure envelope (experimental)",
    ]
    assert scene.value == "Damage vs impact energy"
    # The energy sweep picks its own fast tier; nothing runs before a click.
    assert at.selectbox(key="anim_sweep_tier").value == "empirical"
    assert any(b.label == "Preview stills" for b in at.button)
    assert not [b for b in at.button if b.label == "Render 1080p MP4"]
    assert not at.image
    at = _anim_scene(at, "Exploded delamination stack")
    assert not [s for s in at.selectbox if s.label == "Tier for the sweep"]


def test_animate_energy_sweep_needs_impact_mode(_no_stats) -> None:
    at = _app_test()
    at.radio(key="input_mode").set_value("C-scan inspection").run()
    _no_exception(at)
    assert any("Complete the sidebar configuration" in i.value for i in at.info)
    assert not [b for b in at.button if b.label == "Preview stills"]


def test_animate_energy_sweep_preview_stills(_no_stats) -> None:
    at = _click(_app_test(), "Preview stills")
    _no_exception(at)
    assert not at.error, [e.value for e in at.error]
    assert [c for im in at.image for c in im.captions] == ["t = 0", "t = 0.5", "t = 1"]
    preview = at.session_state["anim_preview"]
    assert preview["key"][0] == "energy-sweep" and len(preview["pngs"]) == 3
    assert preview["estimate_s"] > 0
    assert any("Rendering 300 frames at 1920 × 1080" in c.value for c in at.caption)
    assert any(b.label == "Render 1080p MP4" for b in at.button)
    # Another scene has no preview until it is asked for.
    at = _anim_scene(at, "Exploded delamination stack")
    assert not at.image


def test_animate_render_writes_a_video(_no_stats, monkeypatch) -> None:
    from tests.viz.anim._anim_helpers import needs_ffmpeg

    needs_ffmpeg()
    asked = _tiny_encode(monkeypatch)
    at = _anim_scene(_app_test(), "Exploded delamination stack")
    at = _click(at, "Preview stills")
    at = _click(at, "Render 1080p MP4")
    _no_exception(at)
    assert not at.error, [e.value for e in at.error]
    assert len(asked) == 1 and asked[0].size == (1920, 1080) and asked[0].n_frames == 300
    video = at.session_state["anim_video"]
    assert video["bytes"][4:8] == b"ftyp"  # an MP4
    assert video["name"] == "bvidfe_damage-stack_IM7-8552_8ply_30J_comp.mp4"
    assert at.session_state["anim_busy"] is False
    assert at.get("video")
    assert [d.label for d in at.download_button if d.label == "Download MP4"]
    assert any("1920 × 1080, 2 frames at 2 fps" in c.value for c in at.caption)


def test_animate_without_ffmpeg_says_how_to_install_it(_no_stats, monkeypatch) -> None:
    import bvidfe.viz.anim as anim

    def _missing(*args, **kwargs):
        raise anim.FFmpegNotFoundError("MP4 output needs ffmpeg, which was not found")

    monkeypatch.setattr(anim, "find_ffmpeg", lambda: None)
    monkeypatch.setattr(anim, "encode_timeline", _missing)
    at = _anim_scene(_app_test(), "Exploded delamination stack")
    at = _click(at, "Preview stills")
    assert any('pip install "bvidfe[anim]"' in w.value for w in at.warning)
    at = _click(at, "Render 1080p MP4")
    _no_exception(at)
    (err,) = [e.value for e in at.error]
    assert "MP4 rendering needs ffmpeg" in err and "bvidfe[anim]" in err
    assert "apt install ffmpeg" in err
    assert at.session_state["anim_busy"] is False
    assert "anim_video" not in at.session_state


def test_animate_one_render_at_a_time(_no_stats, monkeypatch) -> None:
    import bvidfe.viz.anim as anim

    calls: list = []
    monkeypatch.setattr(anim, "encode_timeline", lambda *a, **k: calls.append(1))
    at = _anim_scene(_app_test(), "Exploded delamination stack")
    at = _click(at, "Preview stills")
    at.session_state["anim_busy"] = True  # a render of this session is running
    at.run()
    (render,) = [b for b in at.button if b.label == "Render 1080p MP4"]
    assert render.disabled
    assert [b for b in at.button if b.label == "Preview stills"][0].disabled
    assert not calls


def test_animate_fe3d_ramp_is_gated_by_the_mesh_cap(_no_stats) -> None:
    at = _app_test({"lx": "1000", "ly": "1000"})
    at = _anim_scene(at, "fe3d load ramp to first-ply failure")
    assert any("exceeding the safe cap" in e.value for e in at.error), [e.value for e in at.error]
    assert not [b for b in at.button if b.label == "Preview stills"]
    assert any("default 5 mm fe3d mesh" in c.value for c in at.caption)


def test_animate_fe3d_ramp_preview(_no_stats) -> None:
    at = _anim_scene(_app_test(_SMALL_FE3D), "fe3d load ramp to first-ply failure")
    assert any("the sidebar's fe3d mesh" in c.value for c in at.caption)
    at = _click(at, "Preview stills")
    _no_exception(at)
    assert not at.error, [e.value for e in at.error]
    assert len(at.image) == 3
    scene, config_json = at.session_state["anim_preview"]["key"]
    assert scene == "cai-ramp" and json.loads(config_json)["tier"] == "fe3d"


def test_animate_blister_preview(_no_stats) -> None:
    at = _anim_scene(_app_test(), "Delamination blister, buckling to growth")
    assert any("thin film on a rigid substrate" in c.value for c in at.caption)
    at = _click(at, "Preview stills")
    _no_exception(at)
    assert not at.error, [e.value for e in at.error]
    assert len(at.image) == 3
    scene, config_json = at.session_state["anim_preview"]["key"]
    assert scene == "blister" and json.loads(config_json)["tier"] == "semi_analytical"


def test_animate_blister_says_why_it_cannot_animate(_no_stats) -> None:
    at = _anim_scene(_app_test({"ld": "tension"}), "Delamination blister, buckling to growth")
    at = _click(at, "Preview stills")
    _no_exception(at)
    (err,) = [e.value for e in at.error]
    assert err.startswith("Cannot animate this configuration: no delamination grows")


def _few_tier_energies(monkeypatch) -> list:
    """Make the tier comparison build 4 energies; returns the fe3d point
    counts it was asked for."""
    from bvidfe.viz.anim.scenes import tier_comparison

    asked: list = []
    real = tier_comparison.build_timeline

    def _build(cfg, *, fe3d_points=0, **kw):
        asked.append(fe3d_points)
        return real(cfg, n_energies=4, fe3d_points=min(fe3d_points, 1))

    monkeypatch.setattr(tier_comparison, "build_timeline", _build)
    return asked


def test_animate_tier_comparison_preview(_no_stats, monkeypatch) -> None:
    asked = _few_tier_energies(monkeypatch)
    at = _anim_scene(_app_test(), "Strength by tier, and the mechanism that sets it")
    assert at.checkbox(key="anim_tier_fe3d").value is False
    at = _click(at, "Preview stills")
    _no_exception(at)
    assert not at.error, [e.value for e in at.error]
    assert len(at.image) == 3 and asked == [0]
    scene, config_json = at.session_state["anim_preview"]["key"]
    assert scene == "tier-comparison" and json.loads(config_json)["tier"] == "empirical"
    # With fe3d: its own scene id and the fe3d mesh.
    at.checkbox(key="anim_tier_fe3d").check().run()
    at = _click(at, "Preview stills")
    _no_exception(at)
    assert asked == [0, 4]
    scene, config_json = at.session_state["anim_preview"]["key"]
    assert scene == "tier-comparison+fe3d" and json.loads(config_json)["tier"] == "fe3d"


def test_animate_biaxial_envelope_preview(_no_stats, monkeypatch) -> None:
    """The envelope sweeps the loading and the ratio: whatever the sidebar's,
    the timeline is built from one config (one cache entry)."""
    from bvidfe.viz.anim.scenes import biaxial_envelope

    asked: list = []
    real = biaxial_envelope.build_timeline

    def _build(cfg, *args, **kw):
        asked.append((cfg.tier, cfg.loading, cfg.transverse_stress_ratio))
        return real(cfg, n_ratios=3)

    monkeypatch.setattr(biaxial_envelope, "build_timeline", _build)
    at = _anim_scene(
        _app_test({"ld": "tension", "tr": "0.5"}), "Biaxial failure envelope (experimental)"
    )
    assert any("not validated" in c.value for c in at.caption)
    at = _click(at, "Preview stills")
    _no_exception(at)
    assert not at.error, [e.value for e in at.error]
    assert len(at.image) == 3
    assert asked == [("empirical", "compression", 0.0)]
    scene, config_json = at.session_state["anim_preview"]["key"]
    d = json.loads(config_json)
    assert scene == "biaxial-envelope"
    assert (d["tier"], d["loading"], d["transverse_stress_ratio"]) == (
        "empirical",
        "compression",
        0,
    )


def test_animate_tier_comparison_needs_impact_mode(_no_stats) -> None:
    at = _app_test()
    at.radio(key="input_mode").set_value("C-scan inspection").run()
    at = _anim_scene(at, "Strength by tier, and the mechanism that sets it")
    assert not [b for b in at.button if b.label == "Preview stills"]


# ---------------------------------------------------------------------------
# C-scan mode: a scan that does not fit the layup (#214)
# ---------------------------------------------------------------------------


def _cscan(interface_index: int = 3) -> dict:
    """A valid C-scan file: one 20 x 12 mm (semi-axes) delamination."""
    from bvidfe.damage.io import damage_state_to_dict
    from bvidfe.damage.state import DamageState, DelaminationEllipse

    ellipse = DelaminationEllipse(interface_index, (75.0, 50.0), 20.0, 12.0, 45.0)
    return damage_state_to_dict(DamageState([ellipse], dent_depth_mm=0.2))


def _upload_cscan(at, scan: dict):
    """Switch to C-scan mode (if it is not on) and upload ``scan``."""
    from streamlit.testing.v1 import AppTest

    if not hasattr(AppTest, "file_uploader"):
        pytest.skip("this Streamlit's AppTest cannot upload a file")
    if at.radio(key="input_mode").value != "C-scan inspection":
        at.radio(key="input_mode").set_value("C-scan inspection").run()
    content = json.dumps(scan).encode()
    return at.file_uploader[0].set_value(("scan.json", content, "application/json")).run()


def test_cscan_outside_the_layup_is_an_error_not_a_traceback(_no_stats) -> None:
    """A valid scan of a thicker part, uploaded before the layup is edited,
    used to turn the page into a ``ValueError`` traceback: the config was
    built unguarded for the Export NCR tab, and Export NCR and Animate did
    not render. It is a sidebar error, and the run is blocked."""
    at = _upload_cscan(_app_test(), _cscan(interface_index=12))
    _no_exception(at)
    (err,) = [e.value for e in at.sidebar.error]
    assert "interface_index 12 is outside the 8-ply layup" in err
    # Every tab renders, Animate (the last one) too.
    assert any(r.key == "anim_scene" for r in at.radio)
    at = _run_analysis(at)
    _no_exception(at)
    assert at.session_state["last_result"] is None
    assert any("Configuration is incomplete" in e.value for e in at.error)

    # The same scan runs once the layup has that interface.
    at.text_area(key="layup_text").set_value(", ".join(["0, 45, -45, 90, 90, -45, 45, 0"] * 2))
    at = _run_analysis(at)
    _no_exception(at)
    assert not at.error, [e.value for e in at.error]
    (delam,) = at.session_state["last_result"]["config"].damage.delaminations
    assert delam.interface_index == 12


# ---------------------------------------------------------------------------
# Onset preview, hidden inputs, stale banner and share links (#215)
# ---------------------------------------------------------------------------

FE3D_PRESET = "FE3D detailed (T800/epoxy, 15 J, coarse mesh)"


def _reopen_link(at):
    """A fresh session on the URL that ``at`` shows."""
    query = {k: v if isinstance(v, str) else v[0] for k, v in at.query_params.items()}
    return _app_test(query)


def _knockdown(at) -> float:
    return at.session_state["last_result"]["result_dict"]["knockdown"]


def _set_layup(at, text: str):
    return at.text_area(key="layup_text").set_value(text).run()


def test_onset_preview_uses_the_impact_location(_no_stats) -> None:
    """The preview gave the onset energy of a centre impact beside the
    damage area of the off-centre one: 0.84 J at (10, 10) on the default
    panel, where the run's is 0.43 J."""
    from bvidfe.core.geometry import ImpactorGeometry, PanelGeometry
    from bvidfe.core.laminate import Laminate
    from bvidfe.core.material import MATERIAL_LIBRARY
    from bvidfe.impact.olsson import onset_energy

    args = (
        Laminate(MATERIAL_LIBRARY["IM7/8552"], [0, 45, -45, 90, 90, -45, 45, 0], 0.152),
        PanelGeometry(150.0, 100.0),
        ImpactorGeometry(diameter_mm=16.0),
    )
    corner = onset_energy(*args, location_xy_mm=(10.0, 10.0))
    centre = onset_energy(*args)
    assert corner < 0.6 * centre
    for query, expected in (({"x0": "10", "y0": "10"}, corner), ({}, centre)):
        at = _app_test(query)
        _no_exception(at)
        (preview,) = [i.value for i in at.info if i.value.startswith("E_onset")]
        assert preview.startswith(f"E_onset ≈ **{expected:.2f} J**")


def test_impact_inputs_survive_cscan_mode(_no_stats) -> None:
    """12 J and 25 mm used to come back as 30 J and 16 mm."""
    at = _app_test()
    at.number_input(key="energy_J").set_value(12.0).run()
    at.number_input(key="diameter_mm").set_value(25.0).run()
    at.radio(key="input_mode").set_value("C-scan inspection").run()
    at.radio(key="loading").set_value("tension").run()  # a second run without them
    at.radio(key="input_mode").set_value("Impact event").run()
    _no_exception(at)
    for key, value in (("energy_J", 12.0), ("diameter_mm", 25.0)):
        widget = at.number_input(key=key)
        assert widget.value == value
        # The browser is told too; it would show the widget's default.
        assert widget.proto.set_value and widget.proto.value == value


def test_mesh_inputs_survive_a_tier_change(_no_stats) -> None:
    at = _app_test({"t": "fe3d"})
    at.number_input(key="in_plane_size_mm").set_value(10.0).run()
    at.number_input(key="elements_per_ply").set_value(2).run()
    at.selectbox(key="tier").set_value("empirical").run()
    at.selectbox(key="tier").set_value("fe3d").run()
    _no_exception(at)
    assert at.number_input(key="in_plane_size_mm").value == 10.0
    assert at.number_input(key="elements_per_ply").value == 2


def test_an_input_edited_after_it_was_hidden_keeps_the_edit(_no_stats) -> None:
    """Hide, show, edit, hide, show: the last edit, not the value the input
    had when it was first kept (nor its seed)."""
    at = _app_test()
    for size in (10.0, 20.0):
        at.selectbox(key="tier").set_value("fe3d").run()
        at.number_input(key="in_plane_size_mm").set_value(size).run()
        at.selectbox(key="tier").set_value("empirical").run()
        at.selectbox(key="tier").set_value("fe3d").run()
        assert at.number_input(key="in_plane_size_mm").value == size
        at.selectbox(key="tier").set_value("empirical").run()


def test_ncr_form_survives_a_layup_typo(_no_stats) -> None:
    """The form is not rendered while the sidebar is invalid and no analysis
    is attached; what was typed in it was lost with it."""
    from datetime import date

    typed = {
        "ncr_number": "NCR-7",
        "ncr_rev": "C",
        "ncr_originator": "A. Engineer",
        "ncr_program": "Wing-Box-X",
        "ncr_pn": "PN-12345",
        "ncr_part_name": "Lower skin",
        "ncr_serial": "SN-1",
        "ncr_wo": "WO-2",
        "ncr_qty": "3",
        "ncr_station": "Bay 4",
        "ncr_dims": "25 mm dent",
    }
    at = _app_test()
    for key, value in typed.items():
        at.text_input(key=key).set_value(value)
    at.text_area(key="ncr_desc").set_value("Tool drop.")
    at.date_input(key="ncr_date").set_value(date(2026, 3, 4))
    at.selectbox(key="ncr_found_during").set_value("Final inspection")
    at.selectbox(key="ncr_nc_type").set_value("Porosity / voids")
    at.number_input(key="ncr_dent_thr").set_value(0.5)
    at.run()
    at = _set_layup(at, "0, 45, x")
    assert not [t for t in at.text_input if t.key == "ncr_pn"]  # the form is hidden
    at = _set_layup(at, "0, 45, -45, 90, 90, -45, 45, 0")
    _no_exception(at)
    for key, value in typed.items():
        assert at.text_input(key=key).value == value, key
    assert at.text_area(key="ncr_desc").value == "Tool drop."
    assert at.date_input(key="ncr_date").value == date(2026, 3, 4)
    assert at.selectbox(key="ncr_found_during").value == "Final inspection"
    assert at.selectbox(key="ncr_nc_type").value == "Porosity / voids"
    assert at.number_input(key="ncr_dent_thr").value == 0.5


def test_ncr_form_defaults(_no_stats, monkeypatch) -> None:
    """The defaults of the form, which are now seeded in session state."""
    from datetime import date

    app_module = _import_app(monkeypatch)
    at = _app_test()
    today = date.today()
    assert at.text_input(key="ncr_number").value == f"NCR-{today:%Y%m%d}-001"
    assert at.text_input(key="ncr_rev").value == "-"
    assert at.text_input(key="ncr_qty").value == "1"
    assert at.text_input(key="ncr_pn").value == ""
    assert at.date_input(key="ncr_date").value == today
    assert at.selectbox(key="ncr_found_during").value == "In-service / field inspection"
    assert at.selectbox(key="ncr_nc_type").value == "Impact damage (BVID/VID)"
    assert at.number_input(key="ncr_dent_thr").value == app_module.BVID_DENT_THRESHOLD_MM


def test_a_rendered_input_is_not_written_back(_no_stats) -> None:
    """Keeping the hidden inputs must not assign the visible ones on every
    run: Streamlit then tells the browser to reset the widget to that value
    (``set_value``), over an edit made while the page was still running."""
    at = _app_test({"t": "fe3d"})
    at.toggle(key="expert_mode").set_value(True).run()
    at.number_input(key="energy_J").set_value(12.0).run()
    for key in ("energy_J", "diameter_mm", "mass_kg", "in_plane_size_mm", "ncr_dent_thr"):
        assert at.number_input(key=key).proto.set_value is False, key
    assert at.text_input(key="ncr_pn").proto.set_value is False


def test_a_preset_still_resets_the_kept_inputs(_no_stats) -> None:
    """Kept values must not win over a preset, whether their widgets are
    visible or hidden when it is chosen; the NCR form is not a preset's."""
    at = _app_test({"t": "fe3d"})
    at.number_input(key="in_plane_size_mm").set_value(10.0).run()
    at.number_input(key="elements_per_ply").set_value(2).run()
    at.number_input(key="energy_J").set_value(12.0).run()
    at.number_input(key="diameter_mm").set_value(25.0).run()
    at.text_input(key="ncr_pn").set_value("PN-1").run()
    at.selectbox(key="tier").set_value("empirical").run()
    at.radio(key="input_mode").set_value("C-scan inspection").run()
    at.selectbox(key="preset_choice").set_value(FE3D_PRESET).run()
    _no_exception(at)
    assert at.radio(key="input_mode").value == "Impact event"
    assert at.number_input(key="energy_J").value == 15.0
    assert at.number_input(key="diameter_mm").value == 16.0
    assert at.number_input(key="in_plane_size_mm").value == 5.0
    assert at.number_input(key="elements_per_ply").value == 1
    assert at.text_input(key="ncr_pn").value == "PN-1"


@pytest.mark.parametrize("change", ["Lx", "layup typo", "C-scan mode"])
def test_stale_banner_shows_while_old_results_are_on_the_page(_no_stats, change) -> None:
    """The banner went away when the sidebar became invalid, while the old
    knockdown and both NCR downloads stayed. The NCR tab repeats it."""
    at = _run_analysis(_app_test({"E": "12"}))
    assert not any("stale" in w.value or "this NCR still" in w.value for w in at.warning)
    if change == "Lx":
        at.number_input(key="Lx_mm").set_value(200.0).run()
    elif change == "layup typo":
        at = _set_layup(at, "0, 45, x")
    else:
        at.radio(key="input_mode").set_value("C-scan inspection").run()
    _no_exception(at)
    assert any(m.label == "Knockdown" for m in at.metric)  # still on the page
    (banner,) = [w.value for w in at.warning if "results below are stale" in w.value]
    (ncr,) = [w.value for w in at.warning if "this NCR still reports the last run" in w.value]
    for text in (banner, ncr):
        assert ("Fix or complete the sidebar inputs" in text) is (change != "Lx")


def test_cscan_link_asks_for_the_scan(_no_stats) -> None:
    """A link copied from a C-scan run reopened as a 30 J impact. It opens
    in C-scan mode, says that the scan has to be uploaded, runs nothing,
    and reproduces the analysis once it is."""
    first = _run_analysis(_upload_cscan(_app_test({"ld": "tension"}), _cscan()))
    _no_exception(first)
    assert first.query_params["mode"] in ("cscan", ["cscan"])

    at = _reopen_link(first)
    _no_exception(at)
    assert at.radio(key="input_mode").value == "C-scan inspection"
    assert any("a link cannot carry the scan" in w.value for w in at.warning)
    at = _run_analysis(at)
    _no_exception(at)
    assert at.session_state["last_result"] is None
    assert any("Configuration is incomplete" in e.value for e in at.error)

    at = _upload_cscan(at, _cscan())
    assert not any("a link cannot carry the scan" in w.value for w in at.warning)
    at = _run_analysis(at)
    _no_exception(at)
    assert at.session_state["last_result"]["config"] == first.session_state["last_result"]["config"]
    assert _knockdown(at) == _knockdown(first)


def test_choosing_cscan_mode_by_hand_does_not_mention_a_link(_no_stats) -> None:
    at = _app_test()
    assert "mode" not in at.query_params
    at.radio(key="input_mode").set_value("C-scan inspection").run()
    assert "mode" in at.query_params
    assert not any("a link cannot carry the scan" in w.value for w in at.warning)


def test_unknown_url_mode_is_reported(_no_stats) -> None:
    at = _app_test({"mode": "xray"})
    _no_exception(at)
    assert any("mode=xray (unknown option)" in w.value for w in at.warning)
    assert at.radio(key="input_mode").value == "Impact event"


def test_fe3d_link_carries_the_mesh(_no_stats) -> None:
    at = _app_test({"t": "fe3d"})
    at.number_input(key="in_plane_size_mm").set_value(12.5).run()
    at.number_input(key="elements_per_ply").set_value(2).run()
    at = _reopen_link(at)
    _no_exception(at)
    assert not [w.value for w in at.warning if "shared link" in w.value]
    assert at.number_input(key="in_plane_size_mm").value == 12.5
    assert at.number_input(key="elements_per_ply").value == 2
    # The closed-form tiers have no mesh to share.
    at.selectbox(key="tier").set_value("empirical").run()
    assert "ms" not in at.query_params and "ep" not in at.query_params


@pytest.mark.parametrize("query", [{"ms": "0.1"}, {"ep": "0"}, {"ep": "1.5"}, {"ep": "x"}])
def test_url_mesh_out_of_range_is_dropped(_no_stats, query) -> None:
    at = _app_test({"t": "fe3d", **query})
    _no_exception(at)
    ((key, value),) = query.items()
    assert any(f"{key}={value}" in w.value for w in at.warning), [w.value for w in at.warning]
    assert at.number_input(key="in_plane_size_mm").value == 5.0
    assert at.number_input(key="elements_per_ply").value == 1


@pytest.mark.parametrize("query, used", [({"x0": "40"}, (40, 50)), ({"y0": "30"}, (75, 30))])
def test_link_with_one_coordinate_reopens_at_the_same_point(_no_stats, query, used) -> None:
    """``?x0=40`` ran at (40, 50) but rewrote the link to ``x0=40&y0=0``,
    which reopened on the panel edge and failed."""
    first = _run_analysis(_app_test(query))
    _no_exception(first)
    assert first.session_state["last_result"]["config"].impact.location_xy_mm == used
    at = _run_analysis(_reopen_link(first))
    _no_exception(at)
    assert not at.error, [e.value for e in at.error]
    assert at.session_state["last_result"]["config"].impact.location_xy_mm == used
    assert _knockdown(at) == _knockdown(first)


def test_a_link_from_before_the_new_parameters_opens_the_same_analysis(_no_stats) -> None:
    """The parameters an fe3d link had before ``mode``, ``ms`` and ``ep``."""
    query = {
        "mat": "AS4/8552",
        "lay": "0, 90, 90, 0",
        "lx": "80",
        "ly": "60",
        "E": "7",
        "d": "20",
        "t": "fe3d",
        "ld": "tension",
        "tp": "0.188",
        "bc": "clamped",
        "sh": "flat",
        "m": "2.5",
        "tr": "0.25",
        "x0": "30",
        "y0": "20",
    }
    at = _app_test(query)
    _no_exception(at)
    assert not [w.value for w in at.warning if "link" in w.value]
    for k, v in query.items():
        assert at.query_params[k] in (v, [v]), k
    assert at.radio(key="input_mode").value == "Impact event"
    assert (at.query_params["ms"], at.query_params["ep"]) in (("5", "1"), (["5"], ["1"]))
    assert at.number_input(key="in_plane_size_mm").value == 5.0


# ---------------------------------------------------------------------------
# The display mesh of the closed-form tiers is capped (#216)
# ---------------------------------------------------------------------------


def _coarse_notes(at) -> list[str]:
    return [i.value for i in at.info if i.value.startswith("Drawn on a coarsened mesh")]


def _large_panel_query(side_mm: int, energy_J: float) -> dict:
    layup = ", ".join(["45, 0, -45, 90"] * 3 + ["90, -45, 0, 45"] * 3)
    return {"lx": str(side_mm), "ly": str(side_mm), "lay": layup, "E": str(energy_J)}


def test_large_panel_is_drawn_on_a_capped_mesh_and_the_tabs_say_so(_no_stats) -> None:
    """A closed-form run built the 5 mm display mesh whatever the panel:
    153,600 elements here, and 2.5 GB on a 1000 x 1000 mm panel."""
    from bvidfe.analysis import BvidAnalysis

    at = _run_analysis(_app_test(_large_panel_query(400, 25)))
    _no_exception(at)
    payload = at.session_state["last_result"]
    assert 20_000 < payload["mesh"].n_elements <= 40_000
    assert (payload["mesh"].damage_factors < 1.0).any()  # the damage still shows
    size = payload["mesh_config"].mesh.in_plane_size_mm
    notes = _coarse_notes(at)
    assert len(notes) == 2  # 3D Damage and Damage Severity
    for note in notes:
        assert f"{size:g} mm elements in-plane" in note and "153,600" in note
        assert "can be missing" in note
    # Only the drawing changes.
    assert _knockdown(at) == BvidAnalysis(payload["config"]).run().knockdown


def test_a_coarse_mesh_that_shows_no_delamination_says_so(_no_stats) -> None:
    at = _run_analysis(_upload_cscan(_app_test(_large_panel_query(2000, 25)), _cscan()))
    _no_exception(at)
    payload = at.session_state["last_result"]
    assert payload["damage"].delaminations
    assert (payload["mesh"].damage_factors == 1.0).all()
    notes = _coarse_notes(at)
    assert len(notes) == 2 and all("too small to show" in note for note in notes)


def test_default_panel_display_mesh_is_unchanged(_no_stats) -> None:
    import dataclasses

    import numpy as np

    from bvidfe.analysis import MeshParams
    from bvidfe.analysis.fe_mesh import build_fe_mesh

    at = _run_analysis(_app_test())
    _no_exception(at)
    payload = at.session_state["last_result"]
    assert payload["mesh_config"].mesh == MeshParams()
    expected = build_fe_mesh(
        dataclasses.replace(payload["config"], mesh=MeshParams()), payload["damage"]
    )
    assert expected.n_elements == 4800
    for name in ("node_coords", "element_connectivity", "damage_factors"):
        np.testing.assert_array_equal(getattr(payload["mesh"], name), getattr(expected, name))
    assert not _coarse_notes(at)


def test_display_mesh_params(monkeypatch) -> None:
    """The cap holds at the largest inputs the page takes, and an fe3d run
    is drawn on the mesh it was solved on, whatever its size."""
    from dataclasses import replace

    from bvidfe.analysis import AnalysisConfig, MeshParams
    from bvidfe.analysis.fe_mesh import estimate_fe_mesh_size
    from bvidfe.core.geometry import PanelGeometry
    from bvidfe.impact.mapping import ImpactEvent

    app_module = _import_app(monkeypatch)
    cap = app_module.DISPLAY_MAX_ELEMENTS
    assert cap == 40_000 and app_module.MAX_PLIES < cap
    for n_plies in (1, 24, app_module.MAX_PLIES):
        cfg = AnalysisConfig(
            material="IM7/8552",
            layup_deg=[0.0] * n_plies,
            ply_thickness_mm=0.152,
            panel=PanelGeometry(2000.0, 2000.0),
            impact=ImpactEvent(20.0),
        )
        mesh = app_module._display_mesh_params(cfg)
        assert estimate_fe_mesh_size(replace(cfg, mesh=mesh))["n_elements"] <= cap
        fine = MeshParams(elements_per_ply=2, in_plane_size_mm=2.0)
        for given in (None, fine):
            fe3d = replace(cfg, tier="fe3d", mesh=given)
            assert app_module._display_mesh_params(fe3d) == (given or MeshParams())


def test_fibre_break_help_says_what_the_closed_form_tiers_do(_no_stats) -> None:
    """It said that they ignore the core. They do in compression; in tension
    it is the smallest equivalent hole, with or without a delamination (#206)."""
    from bvidfe.analysis import AnalysisConfig, BvidAnalysis
    from bvidfe.core.geometry import PanelGeometry
    from bvidfe.damage.state import DamageState

    def knockdown(tier: str, loading: str) -> float:
        cfg = AnalysisConfig(
            material="IM7/8552",
            layup_deg=_QI8,
            ply_thickness_mm=0.152,
            panel=PanelGeometry(150.0, 100.0),
            loading=loading,
            tier=tier,
            damage=DamageState([], fiber_break_radius_mm=6.0),
        )
        return BvidAnalysis(cfg).run().knockdown

    for tier in ("empirical", "semi_analytical"):
        assert knockdown(tier, "tension") < 0.6
        assert knockdown(tier, "compression") == 1.0

    at = _app_test()
    at.radio(key="input_mode").set_value("C-scan inspection").run()
    (radius,) = [n for n in at.number_input if n.label == "Fiber-break radius [mm]"]
    text = " ".join(radius.help.split())
    assert "In tension it is the smallest radius of the equivalent hole, in every tier" in text
    assert "In compression the closed-form tiers ignore it" in text
    assert "at the panel centre without a delamination" in text
