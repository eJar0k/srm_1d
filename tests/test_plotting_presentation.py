"""Characterize figure ownership, layout and export using synthetic series."""

import matplotlib.pyplot as plt
from matplotlib.figure import Figure
import numpy as np
import pytest

from srm_1d import plotting
from srm_1d.channels import Channel, SimulationChannels


@pytest.fixture
def series():
    return {
        "time": Channel("Time", "s", np.array([0, 1, 2])),
        "a": Channel("Series A", "", np.array([1, 3, 2])),
        "b": Channel("Series B", "", np.array([2, 1, 3])),
    }


@pytest.fixture
def figure_events(monkeypatch):
    initial_figures = set(plt.get_fignums())
    layout = Figure.tight_layout
    save = Figure.savefig
    events = []

    def record_layout(figure, *args, **kwargs):
        events.append(("layout", figure))
        return layout(figure, *args, **kwargs)

    def record_save(figure, *args, **kwargs):
        events.append(("save", figure))
        return save(figure, *args, **kwargs)

    def unexpected_show(*args, **kwargs):
        pytest.fail("Plotting opened an interactive window")

    monkeypatch.setattr(Figure, "tight_layout", record_layout)
    monkeypatch.setattr(Figure, "savefig", record_save)
    monkeypatch.setattr(plt, "show", unexpected_show)
    try:
        yield events
    finally:
        for figure_number in set(plt.get_fignums()) - initial_figures:
            plt.close(figure_number)


@pytest.fixture(params=["plot_channels", "plot_pressure"])
def draw_series(request, series):
    def draw(*, axes=None, save_path=None):
        if request.param == "plot_channels":
            figure, returned_axes = plotting.plot_channels(
                series, "a", overlay=True, title="Sample chart",
                axes=axes, save_path=save_path,
            )
            assert isinstance(returned_axes, list)
            (axis,) = returned_axes
            return figure, axis

        channels = SimulationChannels()
        # Supply pre-display synthetic values under the wrapper's expected key.
        channels.channels = {
            "time": series["time"],
            "P_head": Channel("Series A", "MPa", series["a"].getData()),
        }
        return plotting.plot_pressure(
            channels, title="Sample chart", ax=axes, save_path=save_path,
        )

    return draw


def test_created_figure_is_laid_out_before_export(
    draw_series, figure_events, tmp_path,
):
    path = tmp_path / "chart.png"
    figure, axis = draw_series(save_path=path)

    assert figure.axes == [axis]
    assert axis.get_title() == "Sample chart"
    assert axis.get_xlabel() == "Time [s]"
    assert axis.get_legend() is not None
    assert figure_events == [("layout", figure), ("save", figure)]
    assert path.read_bytes().startswith(b"\x89PNG\r\n\x1a\n")


def test_supplied_axes_are_exported_without_layout(
    draw_series, figure_events, tmp_path,
):
    supplied_figure, supplied_axes = plt.subplots()
    plt.figure()  # Another figure is current when the caller supplies axes.
    before = plt.get_fignums()
    path = tmp_path / "supplied.png"

    figure, axis = draw_series(axes=supplied_axes, save_path=path)

    assert figure is supplied_figure
    assert axis is supplied_axes
    assert plt.get_fignums() == before
    assert figure_events == [("save", supplied_figure)]
    assert path.read_bytes().startswith(b"\x89PNG\r\n\x1a\n")


def test_stacked_panels_keep_order_without_export(series, figure_events):
    figure, axes = plotting.plot_channels(series, ["b", "a"], title="Stacked")

    assert list(axes) == figure.axes
    assert [axis.get_ylabel() for axis in axes] == ["Series B", "Series A"]
    assert axes[0].get_title() == "Stacked"
    assert axes[-1].get_xlabel() == "Time [s]"
    assert figure_events == [("layout", figure)]


def test_export_errors_propagate(series, figure_events, tmp_path):
    with pytest.raises(ValueError, match="not supported"):
        plotting.plot_channels(
            series, "a", overlay=True, save_path=tmp_path / "chart.invalid",
        )

    figure = plt.gcf()
    assert figure_events == [("layout", figure), ("save", figure)]
