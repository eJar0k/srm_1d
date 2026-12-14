"""
test_plot01_presentation.py — PLOT-01 generic presentation controls.

Headless (Agg), synthetic non-propulsion data only. Covers selectable
horizontal coordinates with independent vertical selection, manual /
automatic limits, linear/log scales, labels, ticks and grid controls,
explicit rejection of incompatible inputs (values never altered), and
unchanged defaults for both the new component and the existing
``plot_channels`` preset (built from synthetic identity-unit channels,
so no simulation or openMotor checkout is needed).
"""

import importlib.util
import os

import numpy as np
import pytest

matplotlib = pytest.importorskip("matplotlib")
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from srm_1d.presentation import (  # noqa: E402
    AxisControls,
    PresentationError,
    apply_controls,
    plot_series,
    resolve_series,
)
from srm_1d.channels import Channel, SimulationChannels  # noqa: E402
from srm_1d import plotting  # noqa: E402


def teardown_function(_):
    plt.close("all")


@pytest.fixture
def series():
    return {
        "sample_index": np.array([1.0, 2.0, 5.0, 10.0, 20.0, 50.0]),
        "elapsed_min": np.array([0.5, 1.0, 2.5, 5.0, 10.0, 25.0]),
        "sensor_a": np.array([20.0, 21.0, 19.0, 23.0, 22.0, 24.0]),
        "sensor_b": np.array([55.0, 54.0, 56.0, 53.0, 52.0, 51.0]),
        "signal": np.array([1.0, 0.8, 0.5, 0.2, 0.05, 0.01]),
        "with_zero": np.array([0.0, 1.0, 2.0, 3.0, 4.0, 5.0]),
        "with_negative": np.array([-1.0, 1.0, 2.0, 3.0, 4.0, 5.0]),
    }


# ---- selectable x, independent y -------------------------------------

def test_selectable_horizontal_coordinate(series):
    fig, ax1 = plot_series(series, "sample_index", "sensor_a")
    np.testing.assert_array_equal(ax1.lines[0].get_xdata(),
                                  series["sample_index"])
    assert ax1.get_xlabel() == "sample_index"
    assert ax1.get_ylabel() == "sensor_a"
    plt.close(fig)

    fig, ax2 = plot_series(series, "elapsed_min", "sensor_a")
    np.testing.assert_array_equal(ax2.lines[0].get_xdata(),
                                  series["elapsed_min"])
    assert ax2.get_xlabel() == "elapsed_min"
    # Same vertical series, values untouched by the x choice.
    np.testing.assert_array_equal(ax2.lines[0].get_ydata(),
                                  series["sensor_a"])
    plt.close(fig)


def test_independent_multiple_y_series(series):
    fig, ax = plot_series(series, "elapsed_min", ["sensor_a", "sensor_b"])
    assert len(ax.lines) == 2
    assert [line.get_label() for line in ax.lines] == ["sensor_a", "sensor_b"]
    assert ax.get_legend() is not None
    np.testing.assert_array_equal(ax.lines[1].get_ydata(), series["sensor_b"])
    plt.close(fig)


def test_inputs_never_mutated(series):
    snapshot = {k: v.copy() for k, v in series.items()}
    plot_series(series, "elapsed_min", "sensor_a")
    for name, values in series.items():
        np.testing.assert_array_equal(values, snapshot[name])
    x, y = resolve_series(series, "elapsed_min", "sensor_a")
    x[0] = -999.0  # returned arrays are copies
    assert series["elapsed_min"][0] == snapshot["elapsed_min"][0]
    assert y is not series["sensor_a"]


# ---- unchanged defaults ----------------------------------------------

def test_defaults_match_existing_preset_conventions(series):
    fig, ax = plot_series(series, "elapsed_min", "sensor_a")
    fig.canvas.draw()
    assert ax.get_xscale() == "linear"
    assert ax.get_yscale() == "linear"
    # Automatic limits: data range bracketed with Matplotlib margins,
    # not clamped to 0 the way the bespoke presets clamp.
    assert ax.get_xlim()[0] < series["elapsed_min"].min()
    assert ax.get_xlim()[1] > series["elapsed_min"].max()
    # Grid on, alpha 0.3 — the existing preset convention.
    fig.canvas.draw()
    gridlines = ax.get_xgridlines()
    assert gridlines and all(gl.get_visible() for gl in gridlines)
    assert abs(gridlines[0].get_alpha() - 0.3) < 1e-9
    assert ax.get_title() == ""
    plt.close(fig)


def test_existing_plot_channels_defaults_unchanged():
    sc = SimulationChannels()
    sc.add("time", Channel("time", "s", np.array([0.0, 1.0, 2.0])))
    sc.add("signal", Channel("signal", "", np.array([1.0, 2.0, 3.0])))
    fig, axes = plotting.plot_channels(sc, "signal", overlay=True)
    ax = axes[0]
    assert ax.get_xlabel() == "Time [s]"
    assert ax.get_xlim()[0] == 0.0  # preset still clamps left to 0
    assert ax.get_yscale() == "linear"
    assert all(gl.get_visible() for gl in ax.get_xgridlines())
    plt.close(fig)


# ---- limits, scales, labels, ticks, grid ------------------------------

def test_manual_limits_and_labels(series):
    controls = AxisControls(
        xlim=(0.0, 30.0), ylim=(10.0, 70.0),
        xlabel="Elapsed [min]", ylabel="Reading", title="Synthetic",
    )
    fig, ax = plot_series(series, "elapsed_min", "sensor_a",
                          controls=controls)
    assert ax.get_xlim() == (0.0, 30.0)
    assert ax.get_ylim() == (10.0, 70.0)
    assert ax.get_xlabel() == "Elapsed [min]"
    assert ax.get_ylabel() == "Reading"
    assert ax.get_title() == "Synthetic"
    plt.close(fig)


def test_partial_limits(series):
    fig, ax = plot_series(series, "elapsed_min", "sensor_a",
                          controls=AxisControls(xlim=(2.0, None)))
    assert ax.get_xlim()[0] == 2.0
    plt.close(fig)


def test_log_scales_and_ticks(series):
    controls = AxisControls(
        xscale="log", yscale="log",
        xlim=(1.0, 100.0), ylim=(0.01, 10.0),
        xticks=(1.0, 10.0, 100.0), yticks=(0.01, 0.1, 1.0, 10.0),
    )
    fig, ax = plot_series(series, "sample_index", "signal",
                          controls=controls)
    fig.canvas.draw()
    assert ax.get_xscale() == "log"
    assert ax.get_yscale() == "log"
    assert ax.get_xlim() == (1.0, 100.0)
    assert ax.get_ylim() == (0.01, 10.0)
    np.testing.assert_allclose(ax.get_xticks(), [1.0, 10.0, 100.0])
    np.testing.assert_allclose(ax.get_yticks(), [0.01, 0.1, 1.0, 10.0])
    plt.close(fig)


def test_grid_off_and_alpha(series):
    fig, ax = plot_series(series, "elapsed_min", "sensor_a",
                          controls=AxisControls(grid=False))
    fig.canvas.draw()
    assert not any(gl.get_visible() for gl in ax.get_xgridlines())
    plt.close(fig)

    fig, ax = plot_series(series, "elapsed_min", "sensor_a",
                          controls=AxisControls(grid_alpha=0.7))
    fig.canvas.draw()
    assert abs(ax.get_xgridlines()[0].get_alpha() - 0.7) < 1e-9
    plt.close(fig)


def test_apply_controls_to_existing_axes(series):
    fig, ax = plt.subplots()
    ax.plot(series["elapsed_min"], series["sensor_a"])
    apply_controls(ax, AxisControls(ylim=(0.0, 100.0), ylabel="Reading"),
                   x_values=series["elapsed_min"],
                   y_values=series["sensor_a"],
                   x_name="elapsed_min", y_name="sensor_a")
    assert ax.get_ylim() == (0.0, 100.0)
    assert ax.get_ylabel() == "Reading"
    plt.close(fig)


# ---- explicit rejection of incompatible inputs ------------------------

@pytest.mark.parametrize("x_name,y_name,match", [
    ("missing_x", "sensor_a", "Unknown x series 'missing_x'"),
    ("elapsed_min", "missing_y", "Unknown y series 'missing_y'"),
])
def test_unknown_series_rejected(series, x_name, y_name, match):
    with pytest.raises(PresentationError, match=match):
        plot_series(series, x_name, y_name)


def test_incompatible_lengths_rejected():
    bad = {"x": [1.0, 2.0, 3.0], "y": [1.0, 2.0]}
    with pytest.raises(PresentationError, match="length 3.*length 2"):
        plot_series(bad, "x", "y")
    # A ValueError subclass: existing handlers keep working.
    with pytest.raises(ValueError):
        resolve_series(bad, "x", "y")


@pytest.mark.parametrize("bad_series,match", [
    ({"x": [], "y": []}, "non-empty"),
    ({"x": [[1.0, 2.0]], "y": [1.0, 2.0]}, "must be 1-D"),
    ({"x": ["a", "b"], "y": [1.0, 2.0]}, "must be numeric"),
    ({"x": [1.0, float("nan")], "y": [1.0, 2.0]}, "non-finite"),
    ({"x": [1.0, 2.0], "y": [1.0, float("inf")]}, "non-finite"),
    ({"x": 1.0, "y": [1.0]}, "must be 1-D"),
])
def test_malformed_series_rejected(bad_series, match):
    x_name = "x"
    with pytest.raises(PresentationError, match=match):
        plot_series(bad_series, x_name, "y")


def test_log_scale_over_non_positive_rejected(series):
    with pytest.raises(PresentationError, match="log scale requires"):
        plot_series(series, "with_zero", "sensor_a",
                    controls=AxisControls(xscale="log"))
    with pytest.raises(PresentationError, match="log scale requires"):
        plot_series(series, "elapsed_min", "with_negative",
                    controls=AxisControls(yscale="log"))
    # The same data on a linear scale is fine and unaltered.
    fig, ax = plot_series(series, "elapsed_min", "with_negative")
    np.testing.assert_array_equal(ax.lines[0].get_ydata(),
                                  series["with_negative"])
    plt.close(fig)


@pytest.mark.parametrize("controls_kwargs,match", [
    ({"xscale": "symlog"}, "xscale must be one of"),
    ({"yscale": "sqrt"}, "yscale must be one of"),
    ({"xscale": "log", "xlim": (0.0, 10.0)}, "log scale"),
    ({"xlim": (10.0, 1.0)}, "low < high"),
    ({"ylim": (5.0, 5.0)}, "low < high"),
    ({"xlim": (0.0, float("inf"))}, "must be finite"),
    ({"xlim": (0.0,)}, r"\(low, high\) pair"),
    ({"xticks": (3.0, 1.0, 2.0)}, "strictly increasing"),
    ({"yticks": (1.0, 1.0)}, "strictly increasing"),
    ({"yscale": "log", "yticks": (0.0, 1.0)}, "log scale"),
    ({"grid_alpha": 1.5}, "grid_alpha"),
    ({"grid": "yes"}, "grid must be"),
])
def test_invalid_controls_rejected(controls_kwargs, match):
    with pytest.raises(PresentationError, match=match):
        AxisControls(**controls_kwargs)


def test_rejection_leaves_no_partial_figure(series):
    before = len(plt.get_fignums())
    with pytest.raises(PresentationError):
        plot_series(series, "with_zero", "sensor_a",
                    controls=AxisControls(xscale="log"))
    assert len(plt.get_fignums()) == before


def test_empty_y_selection_rejected(series):
    with pytest.raises(PresentationError, match="at least one"):
        plot_series(series, "elapsed_min", [])


# ---- synthetic demo ----------------------------------------------------

def test_synthetic_demo_writes_pngs(tmp_path):
    demo_path = os.path.join(
        os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
        "examples", "plot01_presentation_demo.py",
    )
    spec = importlib.util.spec_from_file_location("plot01_demo", demo_path)
    demo = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(demo)

    data = demo.synthetic_series()
    # Non-propulsion synthetic keys only.
    assert set(data) == {"sample_index", "elapsed_min", "sensor_a",
                         "sensor_b", "signal"}

    written = demo.main(str(tmp_path))
    assert len(written) == 4
    for path in written:
        assert os.path.getsize(path) > 1000  # PNG magic bytes present
        with open(path, "rb") as fh:
            assert fh.read(8) == b"\x89PNG\r\n\x1a\n"
