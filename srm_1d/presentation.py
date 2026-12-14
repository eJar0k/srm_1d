"""
presentation.py — Generic, standalone figure presentation controls (PLOT-01)
=============================================================================

A small presentation-only component for already-prepared generic numeric
series. It adds the controls the existing presets in
``srm_1d.plotting`` do not expose — a selectable horizontal series,
manual/automatic axis limits, linear/log scales, axis labels/title,
tick locations and grid visibility — without changing any existing
preset, default, simulation code or plotted values.

Existing-behaviour inventory (why this module exists):

- ``plotting.plot_channels`` already supports choosing the *vertical*
  channel(s) (``names``), a named time channel (``time_name``), display
  units, overlay vs stacked panels, legend labels/colours and an
  optional y-bottom clamp. It always uses a linear time axis starting
  at 0, a fixed ``Time [unit]`` x-label, grid on (alpha 0.3) and
  automatic upper limits; it exposes no scale, tick, label or
  full-limit controls.
- Every bespoke preset (``plot_pressure``, ``plot_thrust``,
  ``plot_flow_snapshot``, ``plot_summary``, ...) likewise hard-codes
  its labels, linear scales, grid and 0-based limits.
- Nothing in ``plotting.py`` selects an arbitrary series as the
  horizontal coordinate, sets log scales, or accepts manual limits.

``plot_series`` below fills exactly that gap for plain
``{name: 1-D array}`` mappings. Callers who already drew on an Axes
can use :func:`apply_controls` directly. Existing presets are
untouched, so their defaults are unchanged by construction.

Unsupported cases (explicit errors, never silent value changes):

- Unknown series names, length-mismatched x/y series, empty, scalar,
  multi-dimensional, non-numeric or non-finite (NaN/inf) series.
- Log scale (or log limits/ticks) over zero/negative/non-positive
  values or bounds.
- Manual limits that are non-finite or not strictly increasing, and
  tick sequences that are non-finite or not strictly increasing.
- Scales other than ``linear``/``log``/``auto`` (``auto`` means the
  Matplotlib default linear scale, i.e. unchanged behaviour).
  Symlog, categorical and datetime axes are not supported here.
- 2-D data, error bars, markers styling and twin axes are out of
  scope; this component only presents prepared 1-D series.

Usage::

    from srm_1d.presentation import AxisControls, plot_series

    series = {"elapsed_min": [...], "sample_index": [...],
              "sensor_a": [...], "signal": [...]}
    # Selectable horizontal coordinate, independent vertical series:
    fig, ax = plot_series(series, "sample_index", "sensor_a")
    # Manual limits + log scale + ticks/grid:
    fig, ax = plot_series(
        series, "elapsed_min", "signal",
        controls=AxisControls(xscale="log", xlim=(0.1, 100.0),
                              xticks=(0.1, 1.0, 10.0, 100.0),
                              xlabel="Elapsed [min]", grid=False),
    )
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Mapping, Optional, Sequence, Tuple, Union

import numpy as np

try:
    import matplotlib.pyplot as plt

    HAS_MATPLOTLIB = True
except ImportError:  # pragma: no cover - exercised only without mpl
    HAS_MATPLOTLIB = False

__all__ = [
    "AxisControls",
    "PresentationError",
    "apply_controls",
    "plot_series",
    "resolve_series",
]

_VALID_SCALES = ("auto", "linear", "log")
SeriesMap = Mapping[str, Sequence[float]]


class PresentationError(ValueError):
    """Raised when generic series or axis controls are incompatible.

    Subclasses :class:`ValueError` so existing ``except ValueError``
    handlers keep working. The message always names the offending
    series/axis and the rejected values; inputs are never altered.
    """


def _validate_limits(limits, scale, axis_label):
    if limits is None:
        return None
    if not isinstance(limits, (tuple, list)) or len(limits) != 2:
        raise PresentationError(
            f"{axis_label} limits must be a (low, high) pair or None, "
            f"got {limits!r}."
        )
    low, high = limits
    checked = []
    for bound_name, bound in (("low", low), ("high", high)):
        if bound is None:
            checked.append(None)
            continue
        try:
            value = float(bound)
        except (TypeError, ValueError) as exc:
            raise PresentationError(
                f"{axis_label} {bound_name} limit must be numeric or "
                f"None, got {bound!r}."
            ) from exc
        if not np.isfinite(value):
            raise PresentationError(
                f"{axis_label} {bound_name} limit must be finite, "
                f"got {bound!r}."
            )
        if scale == "log" and value <= 0:
            raise PresentationError(
                f"{axis_label} {bound_name} limit must be > 0 for a "
                f"log scale, got {value!r}."
            )
        checked.append(value)
    if checked[0] is not None and checked[1] is not None and not checked[0] < checked[1]:
        raise PresentationError(
            f"{axis_label} limits must satisfy low < high, got "
            f"({checked[0]!r}, {checked[1]!r})."
        )
    return tuple(checked)


def _validate_ticks(ticks, scale, axis_label):
    if ticks is None:
        return None
    try:
        values = tuple(float(t) for t in ticks)
    except (TypeError, ValueError) as exc:
        raise PresentationError(
            f"{axis_label} ticks must be a sequence of numbers, got "
            f"{ticks!r}."
        ) from exc
    for value in values:
        if not np.isfinite(value):
            raise PresentationError(
                f"{axis_label} ticks must be finite, got {values!r}."
            )
        if scale == "log" and value <= 0:
            raise PresentationError(
                f"{axis_label} ticks must be > 0 for a log scale, "
                f"got {values!r}."
            )
    if any(b <= a for a, b in zip(values, values[1:])):
        raise PresentationError(
            f"{axis_label} ticks must be strictly increasing, got "
            f"{values!r}."
        )
    return values


@dataclass(frozen=True)
class AxisControls:
    """Generic axis presentation controls. All defaults preserve the
    behaviour of the existing presets: automatic limits, linear
    scales, grid on with alpha 0.3, and Matplotlib's automatic ticks.
    """

    xscale: str = "auto"
    yscale: str = "auto"
    xlim: Optional[Tuple[Optional[float], Optional[float]]] = None
    ylim: Optional[Tuple[Optional[float], Optional[float]]] = None
    xlabel: Optional[str] = None
    ylabel: Optional[str] = None
    title: Optional[str] = None
    grid: Optional[bool] = None  # None -> True (existing preset default)
    grid_alpha: float = 0.3
    xticks: Optional[Tuple[float, ...]] = None
    yticks: Optional[Tuple[float, ...]] = None

    def __post_init__(self):
        for axis_label, scale in (("x", self.xscale), ("y", self.yscale)):
            if scale not in _VALID_SCALES:
                raise PresentationError(
                    f"{axis_label}scale must be one of {_VALID_SCALES}, "
                    f"got {scale!r}. Supported scales: 'auto'/'linear' "
                    f"(unchanged default) and 'log'."
                )
        if not np.isfinite(float(self.grid_alpha)) or not 0.0 <= float(self.grid_alpha) <= 1.0:
            raise PresentationError(
                f"grid_alpha must be a finite number in [0, 1], got "
                f"{self.grid_alpha!r}."
            )
        object.__setattr__(
            self, "xlim", _validate_limits(self.xlim, self.xscale, "x")
        )
        object.__setattr__(
            self, "ylim", _validate_limits(self.ylim, self.yscale, "y")
        )
        object.__setattr__(
            self, "xticks", _validate_ticks(self.xticks, self.xscale, "x")
        )
        object.__setattr__(
            self, "yticks", _validate_ticks(self.yticks, self.yscale, "y")
        )
        if self.grid is not None and not isinstance(self.grid, bool):
            raise PresentationError(
                f"grid must be True, False or None, got {self.grid!r}."
            )


def _as_series_array(series, name, role):
    if name not in series:
        available = ", ".join(sorted(str(k) for k in series)) or "<none>"
        raise PresentationError(
            f"Unknown {role} series {name!r}; available series: "
            f"{available}."
        )
    raw = series[name]
    try:
        # copy=True: caller inputs are never mutated or aliased.
        values = np.array(raw, dtype=float, copy=True)
    except (TypeError, ValueError) as exc:
        raise PresentationError(
            f"{role} series {name!r} must be numeric 1-D data: {exc}"
        ) from exc
    if values.ndim != 1:
        raise PresentationError(
            f"{role} series {name!r} must be 1-D, got shape "
            f"{values.shape}."
        )
    if values.size == 0:
        raise PresentationError(
            f"{role} series {name!r} must be non-empty."
        )
    if not np.all(np.isfinite(values)):
        bad = int(np.count_nonzero(~np.isfinite(values)))
        raise PresentationError(
            f"{role} series {name!r} contains {bad} non-finite "
            f"value(s) (NaN/inf); finite prepared series only — "
            f"values are never silently altered."
        )
    return values


def resolve_series(series, x_name, y_name):
    """Validate and return copied ``(x, y)`` float arrays for the named
    series. Raises :class:`PresentationError` on any incompatibility.
    """
    if not isinstance(series, Mapping):
        raise PresentationError(
            f"series must be a mapping of name -> 1-D numeric data, "
            f"got {type(series).__name__}."
        )
    x = _as_series_array(series, x_name, "x")
    y = _as_series_array(series, y_name, "y")
    if x.shape != y.shape:
        raise PresentationError(
            f"Incompatible series: x series {x_name!r} has length "
            f"{x.size} but y series {y_name!r} has length {y.size}; "
            f"both must have the same length."
        )
    return x, y


def _check_log_values(values, scale, axis_label, series_name):
    if scale == "log" and np.any(values <= 0):
        count = int(np.count_nonzero(values <= 0))
        raise PresentationError(
            f"{axis_label} series {series_name!r} contains {count} "
            f"non-positive value(s); a log scale requires all values "
            f"> 0. Values are never silently altered — choose a "
            f"linear scale or prepare positive data."
        )


def apply_controls(ax, controls=None, *, x_values=None, y_values=None,
                   x_name=None, y_name=None):
    """Apply an :class:`AxisControls` to an existing Axes.

    ``x_values``/``y_values`` are the plotted arrays, used only to
    validate log scales explicitly; pass ``x_name``/``y_name`` for
    clearer error messages. ``y_values`` may be one array or a
    sequence of arrays. Returns the Axes.
    """
    if controls is None:
        controls = AxisControls()
    if x_values is not None:
        _check_log_values(
            np.asarray(x_values, dtype=float), controls.xscale, "x",
            x_name if x_name is not None else "<x>",
        )
    if y_values is not None:
        if isinstance(y_values, np.ndarray) or not isinstance(
            y_values, (list, tuple)
        ):
            y_list = [y_values]
        else:
            y_list = list(y_values)
        for y in y_list:
            _check_log_values(
                np.asarray(y, dtype=float), controls.yscale, "y",
                y_name if y_name is not None else "<y>",
            )

    if controls.xscale != "auto":
        ax.set_xscale(controls.xscale)
    if controls.yscale != "auto":
        ax.set_yscale(controls.yscale)
    if controls.xticks is not None:
        ax.set_xticks(controls.xticks)
    if controls.yticks is not None:
        ax.set_yticks(controls.yticks)
    if controls.xlim is not None:
        ax.set_xlim(left=controls.xlim[0], right=controls.xlim[1])
    if controls.ylim is not None:
        ax.set_ylim(bottom=controls.ylim[0], top=controls.ylim[1])
    if controls.xlabel is not None:
        ax.set_xlabel(controls.xlabel)
    if controls.ylabel is not None:
        ax.set_ylabel(controls.ylabel)
    if controls.title is not None:
        ax.set_title(controls.title)
    grid = True if controls.grid is None else controls.grid
    if grid:
        ax.grid(True, alpha=float(controls.grid_alpha))
    else:
        # Passing alpha with False would re-enable the grid in
        # Matplotlib ("line properties are supplied"), so omit it.
        ax.grid(False)
    return ax


def plot_series(series, x_name, y_name, *, controls=None, ax=None,
                label=None, color=None, linewidth=None, save_path=None):
    """Plot prepared generic series ``y_name`` vs ``x_name``.

    Parameters
    ----------
    series : mapping of str -> 1-D numeric sequence
        Already-prepared data. Never mutated.
    x_name, y_name : str or sequence of str
        Horizontal series name and vertical series name(s). Multiple
        y series are overlaid on one Axes with a legend.
    controls : AxisControls, optional
        Defaults preserve existing preset behaviour (linear, automatic
        limits/ticks, grid on alpha 0.3, labels from the series names).
    ax : matplotlib Axes, optional
        Draw here instead of creating a figure.
    label, color, linewidth : optional
        Line styling. ``label`` applies to a single y series (or a
        mapping name->label for several).
    save_path : str, optional
        Save via ``srm_1d.run_artifacts.save_figure``.

    Returns
    -------
    (fig, ax). Raises :class:`PresentationError` (a ``ValueError``)
    before drawing anything when inputs/controls are incompatible.
    """
    if not HAS_MATPLOTLIB:  # pragma: no cover - without matplotlib
        raise PresentationError(
            "matplotlib is not available — cannot plot generic series."
        )
    if isinstance(y_name, str):
        y_names = [y_name]
        single_y = True
    else:
        y_names = list(y_name)
        single_y = False
    if not y_names:
        raise PresentationError("y_name must name at least one series.")

    if controls is None:
        controls = AxisControls()

    # Validate everything before creating/drawing on any Axes, so a
    # rejected call leaves no partial figure behind.
    x, _ = resolve_series(series, x_name, y_names[0])
    y_arrays = []
    for name in y_names:
        _, y = resolve_series(series, x_name, name)
        y_arrays.append(y)
    _check_log_values(x, controls.xscale, "x", x_name)
    for name, y in zip(y_names, y_arrays):
        _check_log_values(y, controls.yscale, "y", name)

    own_fig = ax is None
    if own_fig:
        fig, ax = plt.subplots()
    else:
        fig = ax.get_figure()

    labels = {}
    if isinstance(label, Mapping):
        labels = dict(label)
    for i, (name, y) in enumerate(zip(y_names, y_arrays)):
        line_label = labels.get(name)
        if line_label is None and not single_y:
            line_label = name
        if line_label is None and label and not isinstance(label, Mapping):
            line_label = label
        kwargs = {}
        if line_label is not None:
            kwargs["label"] = line_label
        if color is not None:
            kwargs["color"] = color if single_y else list(color)[i] \
                if isinstance(color, Sequence) and not isinstance(color, str) else color
        if linewidth is not None:
            kwargs["linewidth"] = linewidth
        ax.plot(x, y, **kwargs)

    if not single_y:
        ax.legend(loc="best")

    # Labels default to the series names (unchanged preset behaviour:
    # xlabel is the horizontal coordinate, ylabel the vertical one).
    effective = controls
    if effective.xlabel is None or effective.ylabel is None:
        effective = AxisControls(
            xscale=controls.xscale, yscale=controls.yscale,
            xlim=controls.xlim, ylim=controls.ylim,
            xlabel=controls.xlabel if controls.xlabel is not None else str(x_name),
            ylabel=controls.ylabel if controls.ylabel is not None else (
                str(y_names[0]) if single_y else ""
            ),
            title=controls.title, grid=controls.grid,
            grid_alpha=controls.grid_alpha,
            xticks=controls.xticks, yticks=controls.yticks,
        )
    apply_controls(ax, effective, x_values=x, y_values=y_arrays,
                   x_name=str(x_name),
                   y_name=str(y_names[0]) if single_y else "<y series>")

    if own_fig:
        fig.tight_layout()
    if save_path:
        from srm_1d.run_artifacts import save_figure

        save_figure(fig, save_path)
    return fig, ax
