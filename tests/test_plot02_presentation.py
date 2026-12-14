"""
test_plot02_presentation.py — SRM PLOT-02 (#62) presets, styling, export.

Headless (Agg), synthetic non-propulsion data only. Covers the
StylePreset registry (incl. colorblind-safe palette), legend/label
styling, explicit-controls-over-preset precedence, validated figure
export (png/svg/pdf), secondary-axis parity with the openMotor
component, PLOT-01 default preservation (backwards-compatible
(fig, ax) return without a twin), and the synthetic demo outputs.
"""

import importlib.util
import os
import struct

import numpy as np
import pytest

matplotlib = pytest.importorskip("matplotlib")
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import to_hex  # noqa: E402

from srm_1d.presentation import (  # noqa: E402
    AxisControls,
    PresentationError,
    StylePreset,
    apply_preset,
    available_presets,
    export_figure,
    get_preset,
    plot_series,
)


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
        "with_negative": np.array([-1.0, 1.0, 2.0, 3.0, 4.0, 5.0]),
    }


# ---- registry / defaults ----------------------------------------------

def test_registry_and_lookup():
    names = available_presets()
    for expected in ("default", "presentation", "print",
                     "colorblind", "minimal"):
        assert expected in names
    assert get_preset("default").name == "default"
    custom = StylePreset(name="mine")
    assert get_preset(custom) is custom
    with pytest.raises(PresentationError, match="Unknown preset 'nope'"):
        get_preset("nope")


def test_default_preset_preserves_plot01_behaviour(series):
    fig, ax = plot_series(series, "elapsed_min", "sensor_a",
                          preset="default")
    fig.canvas.draw()
    assert ax.lines[0].get_linewidth() == pytest.approx(1.5)  # mpl default
    assert ax.get_xgridlines()[0].get_alpha() == pytest.approx(0.3)
    assert ax.get_xlabel() == "elapsed_min"  # PLOT-01 label defaults
    plt.close(fig)


def test_plot01_two_tuple_return_preserved_without_twin(series):
    result = plot_series(series, "elapsed_min", "sensor_a")
    assert len(result) == 2
    fig, ax = result
    plt.close(fig)
    result3 = plot_series(series, "elapsed_min", "sensor_a",
                          y2_name="signal")
    assert len(result3) == 3
    plt.close(result3[0])


# ---- preset properties --------------------------------------------------

def test_presentation_preset_fonts_and_linewidth(series):
    fig, ax = plot_series(
        series, "elapsed_min", "sensor_a", preset="presentation",
        controls=AxisControls(title="T"),
    )
    fig.canvas.draw()
    assert ax.xaxis.label.get_size() == 14.0
    assert ax.yaxis.label.get_size() == 14.0
    assert ax.title.get_size() == 16.0
    assert ax.lines[0].get_linewidth() == 2.5
    assert {t.get_fontsize() for t in ax.get_xticklabels()} == {12.0}
    plt.close(fig)


def test_colorblind_preset_palette(series):
    fig, ax = plot_series(series, "elapsed_min", ["sensor_a", "sensor_b"],
                          preset="colorblind")
    colors = [to_hex(ln.get_color()) for ln in ax.lines]
    palette = [c.lower() for c in get_preset("colorblind").colors]
    assert colors == palette[:2]
    assert len(set(palette)) == 8  # all distinct
    plt.close(fig)


def test_minimal_and_print_presets(series):
    fig, ax = plot_series(series, "elapsed_min", "sensor_a",
                          preset="minimal")
    fig.canvas.draw()
    assert not ax.spines["top"].get_visible()
    assert not ax.spines["right"].get_visible()
    assert not any(gl.get_visible() for gl in ax.get_xgridlines())
    plt.close(fig)

    fig, ax = plot_series(series, "elapsed_min", "sensor_a",
                          preset="print")
    fig.canvas.draw()
    assert not any(gl.get_visible() for gl in ax.get_xgridlines())
    assert ax.lines[0].get_linewidth() == 1.5
    plt.close(fig)


def test_preset_legend_styling(series):
    fig, ax = plot_series(series, "elapsed_min", ["sensor_a", "sensor_b"],
                          preset="presentation")
    legend = ax.get_legend()
    assert legend is not None
    assert {t.get_fontsize() for t in legend.get_texts()} == {12.0}
    plt.close(fig)

    custom = StylePreset(name="lg", legend_loc="lower right",
                         legend_framealpha=0.5, legend_fontsize=9.0)
    fig, ax = plot_series(series, "elapsed_min", ["sensor_a", "sensor_b"],
                          preset=custom)
    legend = ax.get_legend()
    assert legend.get_frame().get_alpha() == pytest.approx(0.5)
    fig.canvas.draw()  # loc applied at creation: must render cleanly
    plt.close(fig)


def test_explicit_controls_override_preset(series):
    fig, ax = plot_series(
        series, "elapsed_min", "sensor_a", preset="presentation",
        controls=AxisControls(grid=False),
    )
    fig.canvas.draw()
    assert not any(gl.get_visible() for gl in ax.get_xgridlines())
    plt.close(fig)

    custom = StylePreset(name="a", grid_alpha=0.55)
    fig, ax = plot_series(series, "elapsed_min", "sensor_a", preset=custom)
    fig.canvas.draw()
    assert ax.get_xgridlines()[0].get_alpha() == pytest.approx(0.55)
    plt.close(fig)

    fig, ax = plot_series(
        series, "elapsed_min", "sensor_a", preset=custom,
        controls=AxisControls(grid_alpha=0.9),
    )
    fig.canvas.draw()
    assert ax.get_xgridlines()[0].get_alpha() == pytest.approx(0.9)
    plt.close(fig)

    fig, ax = plot_series(
        series, "elapsed_min", "sensor_a", preset="colorblind",
        linewidth=4.0, color="#123456",
    )
    assert ax.lines[0].get_linewidth() == 4.0
    assert to_hex(ax.lines[0].get_color()) == "#123456"
    plt.close(fig)


def test_apply_preset_directly(series):
    fig, ax = plt.subplots()
    ax.plot(series["elapsed_min"], series["sensor_a"])
    ax.legend(["sensor_a"])
    apply_preset(ax, "presentation")
    assert ax.xaxis.label.get_size() == 14.0
    assert {t.get_fontsize() for t in ax.get_legend().get_texts()} == {12.0}
    plt.close(fig)


@pytest.mark.parametrize("kwargs,match", [
    ({"name": ""}, "non-empty"),
    ({"label_fontsize": 0.0}, "label_fontsize"),
    ({"title_fontsize": -1.0}, "title_fontsize"),
    ({"tick_labelsize": float("inf")}, "tick_labelsize"),
    ({"legend_fontsize": -2.0}, "legend_fontsize"),
    ({"linewidth": 0.0}, "linewidth"),
    ({"grid_alpha": 1.5}, "grid_alpha"),
    ({"legend_framealpha": -0.1}, "legend_framealpha"),
    ({"legend_loc": "middle"}, "legend_loc"),
    ({"grid": "yes"}, "grid must be"),
    ({"spines": "no"}, "spines must be"),
    ({"colors": ()}, "colors"),
    ({"colors": ("",)}, "colors"),
])
def test_invalid_presets_rejected(kwargs, match):
    with pytest.raises(PresentationError, match=match):
        StylePreset(**kwargs)


def test_unknown_preset_in_plot_series_rejected(series):
    with pytest.raises(PresentationError, match="Unknown preset"):
        plot_series(series, "elapsed_min", "sensor_a",
                    preset="does-not-exist")


# ---- secondary axis parity ----------------------------------------------

def test_secondary_axis_defaults_and_controls(series):
    fig, ax, ax2 = plot_series(series, "elapsed_min", "sensor_a",
                               y2_name="signal")
    np.testing.assert_array_equal(ax2.lines[0].get_ydata(), series["signal"])
    assert ax2.lines[0].get_label() == "signal"
    assert ax2.lines[0].get_linestyle() == "--"  # dashed by convention
    assert ax2.get_ylabel() == "signal"
    legend = ax.get_legend()
    assert [t.get_text() for t in legend.get_texts()] == ["sensor_a", "signal"]
    plt.close(fig)

    fig, ax, ax2 = plot_series(
        series, "elapsed_min", "sensor_a", y2_name="signal",
        preset="presentation",
        controls=AxisControls(y2scale="log", y2lim=(0.01, 10.0),
                              y2ticks=(0.01, 0.1, 1.0),
                              y2label="Signal (log)"),
    )
    fig.canvas.draw()
    assert ax2.get_yscale() == "log"
    assert ax2.get_ylim() == (0.01, 10.0)
    np.testing.assert_allclose(ax2.get_yticks(), [0.01, 0.1, 1.0])
    assert ax2.get_ylabel() == "Signal (log)"
    assert ax2.yaxis.label.get_size() == 14.0  # preset reaches twin
    assert ax.get_yscale() == "linear"  # primary unaffected
    plt.close(fig)


def test_secondary_rejections(series):
    with pytest.raises(PresentationError, match="non-positive"):
        plot_series(series, "elapsed_min", "sensor_a",
                    y2_name="with_negative",
                    controls=AxisControls(y2scale="log"))
    with pytest.raises(PresentationError, match="Unknown y2 series"):
        plot_series(series, "elapsed_min", "sensor_a", y2_name="missing")
    with pytest.raises(PresentationError, match="single series"):
        plot_series(series, "elapsed_min", "sensor_a",
                    y2_name=["signal", "sensor_b"])
    with pytest.raises(PresentationError, match="y2scale must be one of"):
        AxisControls(y2scale="symlog")
    with pytest.raises(PresentationError, match="log scale"):
        AxisControls(y2scale="log", y2lim=(0.0, 1.0))


# ---- figure export --------------------------------------------------------

def _png_size(path):
    with open(path, "rb") as fh:
        header = fh.read(24)
    return struct.unpack(">II", header[16:24])


def test_export_formats_and_dpi(series, tmp_path):
    fig, ax = plot_series(series, "elapsed_min", "sensor_a")
    small = export_figure(fig, tmp_path / "a.png", dpi=50)
    large = export_figure(fig, tmp_path / "b.png", dpi=100)
    assert small.suffix == ".png"
    w_s, h_s = _png_size(small)
    w_l, h_l = _png_size(large)
    assert (w_l, h_l) == (2 * w_s, 2 * h_s)

    svg = export_figure(fig, tmp_path / "c.svg")
    assert b"<svg" in svg.read_bytes()[:2048]

    pdf = export_figure(fig, tmp_path / "d.pdf", bbox_inches="tight")
    assert pdf.read_bytes()[:4] == b"%PDF"

    bare = export_figure(fig, tmp_path / "bare", format="png")
    assert bare.read_bytes()[:8] == b"\x89PNG\r\n\x1a\n"

    nested = export_figure(fig, tmp_path / "x" / "y" / "e.png")
    assert nested.exists()
    plt.close(fig)


@pytest.mark.parametrize("kwargs,match", [
    ({"format": "svg"}, "conflicts"),
    ({"format": "eps"}, "export format must be one of"),
    ({"dpi": 0}, "dpi"),
    ({"dpi": -5}, "dpi"),
    ({"bbox_inches": "pad"}, "bbox_inches"),
])
def test_export_rejections(series, tmp_path, kwargs, match):
    fig, ax = plot_series(series, "elapsed_min", "sensor_a")
    path = tmp_path / "x.png"
    if "format" in kwargs and kwargs["format"] == "eps":
        path = tmp_path / "x.png"
    with pytest.raises(PresentationError, match=match):
        export_figure(fig, path, **kwargs)
    plt.close(fig)


def test_export_unknown_extension_rejected(series, tmp_path):
    fig, ax = plot_series(series, "elapsed_min", "sensor_a")
    with pytest.raises(PresentationError, match="cannot infer"):
        export_figure(fig, tmp_path / "x.eps")
    plt.close(fig)


def test_save_path_still_uses_save_figure(series, tmp_path):
    # PLOT-01 behaviour preserved: save_path goes through
    # run_artifacts.save_figure (PNG by extension here).
    target = tmp_path / "series.png"
    fig, ax = plot_series(series, "elapsed_min", "sensor_a",
                          save_path=target)
    assert target.exists()
    assert target.read_bytes()[:8] == b"\x89PNG\r\n\x1a\n"
    plt.close(fig)


# ---- synthetic demo --------------------------------------------------------

def test_synthetic_demo_writes_outputs(tmp_path):
    demo_path = os.path.join(
        os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
        "examples", "plot02_presentation_demo.py",
    )
    spec = importlib.util.spec_from_file_location("plot02_demo", demo_path)
    demo = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(demo)

    data = demo.synthetic_series()
    assert set(data) == {"sample_index", "elapsed_min", "sensor_a",
                         "sensor_b", "signal"}

    written = demo.main(str(tmp_path))
    assert len(written) == 7
    for path in written:
        assert os.path.getsize(path) > 1000
        with open(path, "rb") as fh:
            magic = fh.read(8)
        if path.endswith(".png"):
            assert magic == b"\x89PNG\r\n\x1a\n"
        elif path.endswith(".pdf"):
            assert magic.startswith(b"%PDF")
        elif path.endswith(".svg"):
            with open(path, "rb") as fh:
                assert b"<svg" in fh.read(2048)
