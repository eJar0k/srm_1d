"""PLOT-01 synthetic-data demonstration (non-propulsion).

Shows, with fixed synthetic weather-sensor-style data only:
  1. the horizontal coordinate is selectable between two prepared
     series (``elapsed_min`` vs ``sample_index``) with the vertical
     series chosen independently;
  2. manual limits, labels, ticks and grid-off presentation controls;
  3. a log x-scale with explicit ticks, and a log y-scale.

No motor/propulsion data, channels, mappings or calculations are used.

Run headlessly (writes PNGs, never opens a window)::

    python examples/plot01_presentation_demo.py [output_dir]
"""

from __future__ import annotations

import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from srm_1d.presentation import AxisControls, plot_series  # noqa: E402


def synthetic_series():
    """Fixed, deterministic, non-propulsion synthetic series."""
    sample_index = np.arange(1, 61, dtype=float)
    elapsed_min = sample_index * 0.5
    sensor_a = 20.0 + 3.0 * np.sin(sample_index / 6.0) + sample_index * 0.02
    sensor_b = 55.0 + 10.0 * np.cos(sample_index / 9.0)
    signal = np.exp(-sample_index / 25.0) * (1.0 + 0.1 * np.sin(sample_index))
    return {
        "sample_index": sample_index,
        "elapsed_min": elapsed_min,
        "sensor_a": sensor_a,
        "sensor_b": sensor_b,
        "signal": signal,
    }


def main(output_dir=None):
    output_dir = output_dir or os.path.join(
        os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
        "plot01-demo",
    )
    os.makedirs(output_dir, exist_ok=True)
    series = synthetic_series()
    written = []

    # 1. Selectable horizontal coordinate, independent vertical choices:
    #    same y series against each candidate x series, plus defaults.
    fig, _ax = plot_series(series, "sample_index", "sensor_a")
    path = os.path.join(output_dir, "default_sample_index_vs_sensor_a.png")
    fig.savefig(path, dpi=120)
    plt.close(fig)
    written.append(path)

    fig, _ax = plot_series(
        series, "elapsed_min", ["sensor_a", "sensor_b"],
        controls=AxisControls(
            xlabel="Elapsed [min]", ylabel="Sensor reading",
            title="Selectable x: elapsed_min (two y series)",
            xlim=(0.0, 30.0), ylim=(10.0, 70.0), grid=False,
        ),
    )
    path = os.path.join(output_dir, "elapsed_min_two_series.png")
    fig.savefig(path, dpi=120)
    plt.close(fig)
    written.append(path)

    # 2. Log x-scale with manual limits and explicit ticks.
    fig, _ax = plot_series(
        series, "sample_index", "signal",
        controls=AxisControls(
            xscale="log", xlim=(1.0, 60.0),
            xticks=(1.0, 2.0, 5.0, 10.0, 20.0, 50.0),
            xlabel="Sample index (log)", ylabel="Signal",
            title="Log x-scale, manual limits and ticks",
        ),
    )
    path = os.path.join(output_dir, "log_x_signal.png")
    fig.savefig(path, dpi=120)
    plt.close(fig)
    written.append(path)

    # 3. Log y-scale.
    fig, _ax = plot_series(
        series, "elapsed_min", "signal",
        controls=AxisControls(
            yscale="log", ylim=(0.01, 2.0),
            yticks=(0.01, 0.1, 1.0),
            xlabel="Elapsed [min]", ylabel="Signal (log)",
            title="Log y-scale",
        ),
    )
    path = os.path.join(output_dir, "log_y_signal.png")
    fig.savefig(path, dpi=120)
    plt.close(fig)
    written.append(path)

    for path in written:
        print(f"wrote {path} ({os.path.getsize(path)} bytes)")
    return written


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else None)
