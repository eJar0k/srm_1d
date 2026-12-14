"""PLOT-02 synthetic-data demonstration (non-propulsion).

Shows, with fixed synthetic weather-sensor-style data only:
  1. reusable appearance presets (presentation sizing, the
     colorblind-safe palette, the print/minimal grid-offs) applied
     through ``plot_series(preset=...)`` with PLOT-01 defaults
     preserved by the ``default`` preset;
  2. a dashed secondary axis with its own log scale/range/label
     (parity with the openMotor PLOT-01/02 component);
  3. validated PNG/SVG/PDF export via ``export_figure``.

No motor/propulsion data, channels, mappings or calculations are used.

Run headlessly (writes files, never opens a window)::

    python examples/plot02_presentation_demo.py [output_dir]
"""

from __future__ import annotations

import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from srm_1d.presentation import (  # noqa: E402
    AxisControls,
    export_figure,
    plot_series,
)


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
        "plot02-demo",
    )
    os.makedirs(output_dir, exist_ok=True)
    series = synthetic_series()
    written = []

    def save(fig, name):
        path = os.path.join(output_dir, name)
        fig.savefig(path, dpi=120)
        plt.close(fig)
        written.append(path)
        return path

    # 1. Default preset == PLOT-01 behaviour; presentation preset.
    fig, _ax = plot_series(series, "sample_index", "sensor_a",
                           preset="default")
    save(fig, "preset_default.png")

    fig, _ax = plot_series(
        series, "elapsed_min", ["sensor_a", "sensor_b"],
        preset="presentation",
        controls=AxisControls(title="Preset: presentation"),
    )
    save(fig, "preset_presentation.png")

    # 2. Colorblind-safe palette + dashed secondary (log) axis.
    fig, _ax, _ax2 = plot_series(
        series, "elapsed_min", "sensor_a", y2_name="signal",
        preset="colorblind",
        controls=AxisControls(
            y2scale="log", y2lim=(0.01, 2.0), y2label="Signal (log)",
            title="Preset: colorblind (secondary axis)",
        ),
    )
    save(fig, "preset_colorblind_secondary.png")

    # 3. Print preset: grid off, compact fonts.
    fig, _ax = plot_series(
        series, "elapsed_min", "sensor_a", preset="print",
        controls=AxisControls(title="Preset: print"),
    )
    save(fig, "preset_print.png")

    # 4. Validated multi-format export of one figure.
    fig, _ax = plot_series(
        series, "elapsed_min", ["sensor_a", "sensor_b"],
        preset="colorblind",
        controls=AxisControls(title="Exported via export_figure"),
    )
    for fmt, dpi in (("png", 150), ("svg", None), ("pdf", None)):
        written.append(str(export_figure(
            fig, os.path.join(output_dir, f"exported.{fmt}"),
            dpi=dpi, bbox_inches="tight",
        )))
    plt.close(fig)

    for path in written:
        print(f"wrote {path} ({os.path.getsize(path)} bytes)")
    return written


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else None)
