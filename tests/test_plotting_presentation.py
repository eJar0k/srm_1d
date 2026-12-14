"""Headless synthetic characterization tests for Matplotlib presentation helpers
in ``srm_1d.plotting`` (REF-01 / #47).

Uses fixed, non-propulsion synthetic arrays, the non-interactive Agg backend,
temporary output paths, and explicit figure cleanup. No solver runs or motor
files are used.
"""

from __future__ import annotations

import inspect

import numpy as np
import pytest

matplotlib = pytest.importorskip("matplotlib")
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from srm_1d import plotting  # noqa: E402
from srm_1d.channels import Channel, SimulationChannels, as_channels  # noqa: E402


def teardown_function(_):
    plt.close("all")


def _synthetic_result():
    """Minimal purely synthetic dict accepted by srm_1d.plotting functions."""
    t = np.array([0.0, 0.5, 1.0, 1.5])
    x = np.array([0.01, 0.02, 0.03, 0.04])
    snaps = []
    for idx, ts in enumerate((0.1, 0.6, 1.2)):
        scale = 1.0 + 0.2 * idx
        snaps.append({
            "t": ts,
            "x": x,
            "P": np.array([2.0e6, 1.8e6, 1.6e6, 1.4e6]) * scale,
            "Mach": np.array([0.05, 0.10, 0.18, 0.25]) * scale,
            "u": np.array([-5.0, 10.0, 25.0, 40.0]) * scale,
            "T": np.array([1000.0, 1100.0, 1200.0, 1300.0]),
            "r_total": np.array([0.004, 0.005, 0.006, 0.007]),
            "r_erosive": np.array([0.001, 0.0015, 0.002, 0.0025]),
            "D_port": np.array([0.020, 0.021, 0.022, 0.023]),
            "endface_msource": np.array([0.2, 0.0, 0.0, 0.1]),
            "is_burning": np.array([1.0, 1.0, 0.0, 0.0]),
        })
    return {
        "time": t,
        "P_head": np.array([1.0e5, 2.0e6, 2.5e6, 1.5e6]),
        "P_exit": np.array([1.0e5, 1.7e6, 2.1e6, 1.2e6]),
        "snapshots": snaps,
    }


def _synthetic_channels():
    """Purely synthetic SimulationChannels in display units (standalone, no openMotor)."""
    res = _synthetic_result()
    sc = as_channels(res)
    sc.channels["P_head"] = Channel("Head-End Pressure", "MPa", res["P_head"] / 1e6)
    sc.channels["P_exit"] = Channel("Nozzle-End Pressure", "MPa", res["P_exit"] / 1e6)
    return sc


def _spy_tight_layout(monkeypatch):
    calls = []
    orig = plt.tight_layout

    def wrapped(*args, **kwargs):
        calls.append((args, kwargs))
        return orig(*args, **kwargs)

    monkeypatch.setattr(plt, "tight_layout", wrapped)
    return calls


def test_plot_channels_own_vs_borrowed_axes_layout_and_save(tmp_path, monkeypatch):
    sc = SimulationChannels()
    sc.add("time", Channel("Time", "s", np.array([0.0, 1.0, 2.0])))
    sc.add("sig_a", Channel("Signal A", "uA", np.array([1.0, 3.0, 2.0])))
    sc.add("sig_b", Channel("Signal B", "uB", np.array([0.5, 1.5, 2.5])))

    calls = _spy_tight_layout(monkeypatch)
    out_stacked = tmp_path / "channels_stacked.png"
    fig, axes = plotting.plot_channels(
        sc, ["sig_a", "sig_b"], title="Synthetic Stacked", save_path=str(out_stacked)
    )
    assert len(axes) == 2
    assert axes[0].get_title() == "Synthetic Stacked"
    assert axes[0].get_ylabel() == "Signal A [uA]"
    assert axes[1].get_ylabel() == "Signal B [uB]"
    assert axes[-1].get_xlabel() == "Time [s]"
    assert len(calls) == 1
    assert out_stacked.is_file() and out_stacked.stat().st_size > 0
    plt.close(fig)

    # Caller-owned axes: preserves caller figure, skips tight_layout, still saves
    calls.clear()
    ext_fig, ext_ax = plt.subplots()
    out_overlay = tmp_path / "channels_overlay.png"
    ret_fig, ret_axes = plotting.plot_channels(
        sc, ["sig_a", "sig_b"], overlay=True, axes=ext_ax,
        title="Synthetic Overlay", save_path=str(out_overlay),
    )
    assert ret_fig is ext_fig
    assert ret_axes == [ext_ax]
    assert ext_ax.get_title() == "Synthetic Overlay"
    assert [t.get_text() for t in ext_ax.get_legend().get_texts()] == ["Signal A", "Signal B"]
    assert len(calls) == 0
    assert out_overlay.is_file() and out_overlay.stat().st_size > 0
    plt.close(ext_fig)


def test_plot_pressure_own_vs_borrowed_axes_and_save(tmp_path, monkeypatch):
    res = _synthetic_channels()
    overlay = {
        "time": np.array([0.0, 0.5, 1.0]),
        "pressure": np.array([0.2, 2.1, 2.4]),
        "label": "Synthetic Ref",
    }

    calls = _spy_tight_layout(monkeypatch)
    out_path = tmp_path / "pressure.png"
    fig, ax = plotting.plot_pressure(
        res, title="Synthetic Pressure", experimental=overlay, save_path=str(out_path)
    )
    assert ax.get_title() == "Synthetic Pressure"
    assert ax.get_xlabel() == "Time [s]"
    assert ax.get_ylabel() == "Head-End Pressure [MPa]"
    assert [t.get_text() for t in ax.get_legend().get_texts()] == [
        "1D PISO (this work)", "Synthetic Ref"
    ]
    assert ax.get_xlim()[0] == pytest.approx(0.0)
    assert ax.get_ylim()[0] == pytest.approx(0.0)
    assert len(calls) == 1
    assert out_path.is_file() and out_path.stat().st_size > 0
    plt.close(fig)

    calls.clear()
    ext_fig, ext_ax = plt.subplots()
    ret_fig, ret_ax = plotting.plot_pressure(res, title="Borrowed", ax=ext_ax)
    assert ret_fig is ext_fig and ret_ax is ext_ax
    assert len(calls) == 0
    plt.close(ext_fig)



def test_plot_flow_snapshot_panels_suptitle_layout_and_save(tmp_path, monkeypatch):
    res = _synthetic_result()
    calls = _spy_tight_layout(monkeypatch)
    out_path = tmp_path / "flow_snapshot.png"

    fig, axes = plotting.plot_flow_snapshot(
        res, snap_index=1, title="Synthetic Flow", save_path=str(out_path)
    )
    assert axes.shape == (3, 2)
    assert [a.get_title() for a in axes.ravel()] == [
        "Pressure",
        "Mach Number",
        "Cell Velocity (sign-banded)",
        "Gas Temperature",
        "Burn Rate",
        "Port Diameter",
    ]
    assert fig._suptitle.get_text() == "Synthetic Flow"
    assert fig._suptitle.get_fontsize() == pytest.approx(14.0)
    assert len(calls) == 1
    assert out_path.is_file() and out_path.stat().st_size > 0
    plt.close(fig)


def test_plot_flow_snapshots_grid_suptitle_layout_and_save(tmp_path, monkeypatch):
    res = _synthetic_result()
    calls = _spy_tight_layout(monkeypatch)
    out_path = tmp_path / "flow_snapshots.png"

    fig, axes = plotting.plot_flow_snapshots(
        res, t_targets=[0.1, 1.2], fields=("P", "u", "unknown_col"),
        title="Synthetic Grid", save_path=str(out_path),
    )
    assert axes.shape == (2, 3)
    assert axes[0, 0].get_title() == "P"
    assert axes[0, 1].get_title() == "u"
    assert "unknown field" in axes[0, 2].texts[0].get_text()
    assert fig._suptitle.get_text() == "Synthetic Grid"
    assert fig._suptitle.get_fontsize() == pytest.approx(13.0)
    assert len(calls) == 1
    assert out_path.is_file() and out_path.stat().st_size > 0
    plt.close(fig)


def test_plot_field_heatmap_panels_colorbars_suptitle_and_save(tmp_path, monkeypatch):
    res = _synthetic_result()
    calls = _spy_tight_layout(monkeypatch)
    out_path = tmp_path / "heatmap.png"

    fig, axes = plotting.plot_field_heatmap(
        res, fields=("P", "u"), title="Synthetic Heatmap", save_path=str(out_path)
    )
    assert len(axes) == 2
    assert len(fig.axes) == 4  # 2 heatmap axes + 2 colorbars
    assert fig._suptitle.get_text() == "Synthetic Heatmap"
    assert fig._suptitle.get_fontsize() == pytest.approx(13.0)
    assert len(calls) == 1
    assert out_path.is_file() and out_path.stat().st_size > 0
    plt.close(fig)


def test_plot_summary_panels_bold_suptitle_layout_and_save(tmp_path, monkeypatch):
    res = _synthetic_channels()
    perf = {
        "thrust": np.array([0.0, 120.0, 150.0, 80.0]),
        "motor_designation": "SYN100",
    }
    calls = _spy_tight_layout(monkeypatch)
    out_path = tmp_path / "summary.png"

    fig, axes = plotting.plot_summary(
        res, performance=perf, title="Synthetic Summary", save_path=str(out_path)
    )
    assert axes.shape == (2, 2)
    assert axes[0, 0].get_title() == "Head-End Pressure"
    assert axes[0, 1].get_title() == "Thrust"
    assert fig._suptitle.get_text() == "Synthetic Summary"
    assert fig._suptitle.get_fontsize() == pytest.approx(14.0)
    assert fig._suptitle.get_fontweight() == "bold"
    assert len(calls) == 1
    assert out_path.is_file() and out_path.stat().st_size > 0
    plt.close(fig)


def test_plot_comparison_single_and_dual_panel_layout_and_save(tmp_path, monkeypatch):
    res = _synthetic_channels()
    ref_p = {"time": np.array([0.0, 1.0]), "pressure": np.array([0.5, 2.0])}
    calls = _spy_tight_layout(monkeypatch)
    out_one = tmp_path / "comp_1panel.png"

    fig1, axes1 = plotting.plot_comparison(
        res, reference=ref_p, ref_label="RefA", title="Comp 1", save_path=str(out_one)
    )
    assert len(axes1) == 1
    assert axes1[0].get_title() == "Comp 1"
    assert [t.get_text() for t in axes1[0].get_legend().get_texts()] == ["1D PISO", "RefA"]
    assert len(calls) == 1
    assert out_one.is_file() and out_one.stat().st_size > 0
    plt.close(fig1)

    calls.clear()
    out_two = tmp_path / "comp_2panel.png"
    perf = {"thrust": np.array([0.0, 100.0, 130.0, 60.0])}
    ref_pf = {
        "time": np.array([0.0, 1.0]),
        "pressure": np.array([5.0e5, 2.0e6]),
        "force": np.array([10.0, 110.0]),
    }
    fig2, axes2 = plotting.plot_comparison(
        res, perf=perf, reference=ref_pf, ref_label="RefB",
        title="Comp 2", save_path=str(out_two),
    )
    assert len(axes2) == 2
    assert axes2[-1].get_xlabel() == "Time [s]"
    assert len(calls) == 1
    assert out_two.is_file() and out_two.stat().st_size > 0
    plt.close(fig2)


def test_plot_grain_regression_panels_suptitle_layout_and_save(tmp_path, monkeypatch):
    metrics = {
        "snap_times": np.array([0.0, 0.5, 1.0]),
        "regression": np.array([[0.0, 0.0], [0.004, 0.005], [0.009, 0.010]]),
        "web": np.array([[0.012, 0.012], [0.008, 0.007], [0.003, 0.002]]),
    }
    calls = _spy_tight_layout(monkeypatch)
    out_path = tmp_path / "grain_reg.png"

    fig, axes = plotting.plot_grain_regression(
        metrics, geo=None, title="Synthetic Regression", save_path=str(out_path)
    )
    assert len(axes) == 2
    assert axes[0].get_title() == "Radial Regression"
    assert axes[1].get_title() == "Web Remaining"
    assert axes[1].get_ylim()[0] == pytest.approx(0.0)
    assert fig._suptitle.get_text() == "Synthetic Regression"
    assert fig._suptitle.get_fontsize() == pytest.approx(14.0)
    assert len(calls) == 1
    assert out_path.is_file() and out_path.stat().st_size > 0
    plt.close(fig)


def test_has_matplotlib_false_returns_none_pair(monkeypatch):
    res = _synthetic_result()
    monkeypatch.setattr(plotting, "HAS_MATPLOTLIB", False)
    assert plotting.plot_channels(res, "P_head") == (None, None)
    assert plotting.plot_pressure(res) == (None, None)
    assert plotting.plot_flow_snapshot(res) == (None, None)
    assert plotting.plot_flow_snapshots(res, [0.1]) == (None, None)
    assert plotting.plot_field_heatmap(res) == (None, None)
    assert plotting.plot_summary(res) == (None, None)
    assert plotting.plot_comparison(res) == (None, None)
    assert plotting.plot_grain_regression({}, None) == (None, None)


def test_public_signatures_and_experimental_symbol_preserved():
    expected_funcs = (
        "plot_channels",
        "plot_pressure",
        "plot_thrust",
        "plot_flow_snapshot",
        "plot_flow_snapshots",
        "plot_field_heatmap",
        "plot_summary",
        "plot_comparison",
        "plot_grain_regression",
        "load_experimental_csv",
    )
    for name in expected_funcs:
        fn = getattr(plotting, name)
        assert callable(fn)
        assert inspect.signature(fn) is not None

    expt = plotting.HASEGAWA_MOTOR_A_EXPERIMENTAL
    assert expt["label"] == "Experimental (Hasegawa)"
    assert len(expt["time"]) == 36
    assert len(expt["pressure"]) == 36
    assert expt["time"][0] == pytest.approx(0.0)
    assert expt["time"][-1] == pytest.approx(4.738)
    assert expt["pressure"][4] == pytest.approx(6.436)


