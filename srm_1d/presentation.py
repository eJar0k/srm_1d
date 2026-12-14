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
- 2-D data, error bars and marker styling are out of scope; this
  component only presents prepared 1-D series. PLOT-02 (#62) adds
  reusable appearance presets (:class:`StylePreset`, incl. a
  colorblind-safe palette), legend/label styling, validated figure
  export (:func:`export_figure`) and secondary-axis parity with the
  openMotor counterpart (openMotor_Ivan PLOT-01/02, PRs #27/#28).
  ``plot_series(save_path=...)`` keeps the existing
  ``run_artifacts.save_figure`` behaviour; ``export_figure`` is the
  explicit validated export API.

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

import os
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Mapping, Optional, Sequence, Tuple

import numpy as np

try:
    import matplotlib.pyplot as plt

    HAS_MATPLOTLIB = True
except ImportError:  # pragma: no cover - exercised only without mpl
    HAS_MATPLOTLIB = False

__all__ = [
    "PRESETS",
    "AxisControls",
    "PresentationError",
    "StylePreset",
    "apply_controls",
    "apply_preset",
    "apply_secondary_controls",
    "available_presets",
    "export_figure",
    "get_preset",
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
    y2scale: str = "auto"
    xlim: Optional[Tuple[Optional[float], Optional[float]]] = None
    ylim: Optional[Tuple[Optional[float], Optional[float]]] = None
    y2lim: Optional[Tuple[Optional[float], Optional[float]]] = None
    xlabel: Optional[str] = None
    ylabel: Optional[str] = None
    y2label: Optional[str] = None
    title: Optional[str] = None
    grid: Optional[bool] = None  # None -> True (existing preset default)
    grid_alpha: float = 0.3
    xticks: Optional[Tuple[float, ...]] = None
    yticks: Optional[Tuple[float, ...]] = None
    y2ticks: Optional[Tuple[float, ...]] = None

    def __post_init__(self):
        for axis_label, scale in (
            ("x", self.xscale),
            ("y", self.yscale),
            ("y2", self.y2scale),
        ):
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
            self, "y2lim", _validate_limits(self.y2lim, self.y2scale, "y2")
        )
        object.__setattr__(
            self, "xticks", _validate_ticks(self.xticks, self.xscale, "x")
        )
        object.__setattr__(
            self, "yticks", _validate_ticks(self.yticks, self.yscale, "y")
        )
        object.__setattr__(
            self, "y2ticks", _validate_ticks(self.y2ticks, self.y2scale, "y2")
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


def apply_secondary_controls(ax2, controls=None, *, y2_values=None,
                             y2_name=None):
    """Apply secondary-axis controls (``y2scale``/``y2lim``/``y2label``/
    ``y2ticks``) to a twin Axes created with ``ax.twinx()``. The grid
    is a primary-axis property and is not re-applied here. Returns ax2.
    """
    if controls is None:
        controls = AxisControls()
    if y2_values is not None:
        _check_log_values(
            np.asarray(y2_values, dtype=float), controls.y2scale, "y2",
            y2_name if y2_name is not None else "<y2>",
        )
    if controls.y2scale != "auto":
        ax2.set_yscale(controls.y2scale)
    if controls.y2ticks is not None:
        ax2.set_yticks(controls.y2ticks)
    if controls.y2lim is not None:
        ax2.set_ylim(bottom=controls.y2lim[0], top=controls.y2lim[1])
    if controls.y2label is not None:
        ax2.set_ylabel(controls.y2label)
    return ax2


# ================================================================
# PLOT-02: appearance presets, styling and figure export
# ================================================================
# Presets supply appearance defaults only. Precedence in plot_series:
# explicit AxisControls / line kwargs > preset > built-in defaults
# (the PLOT-01 behaviour). The "default" preset is a no-op identical
# to passing no preset, so existing callers are unchanged.

_LEGEND_LOCS = (
    "best", "upper right", "upper left", "lower left", "lower right",
    "right", "center left", "center right", "lower center",
    "upper center", "center",
)

# Okabe–Ito palette: distinguishable under common color-vision
# deficiencies (Okabe & Ito, 2008); series identity is never carried
# by colour alone in the demo (twin series is also dashed).
_COLORBLIND_COLORS = (
    "#E69F00", "#56B4E9", "#009E73", "#F0E442",
    "#0072B2", "#D55E00", "#CC79A7", "#000000",
)


def _validate_positive(name, value):
    if value is None:
        return None
    number = float(value)
    if not np.isfinite(number) or number <= 0:
        raise PresentationError(
            f"{name} must be a positive finite number or None, got "
            f"{value!r}."
        )
    return number


def _validate_alpha(name, value):
    if value is None:
        return None
    number = float(value)
    if not np.isfinite(number) or not 0.0 <= number <= 1.0:
        raise PresentationError(
            f"{name} must be in [0, 1] or None, got {value!r}."
        )
    return number


@dataclass(frozen=True)
class StylePreset:
    """Reusable appearance preset. Every field defaults to ``None``,
    meaning "leave the current Matplotlib / PLOT-01 default alone".
    """

    name: str = "custom"
    grid: Optional[bool] = None
    grid_alpha: Optional[float] = None
    label_fontsize: Optional[float] = None
    title_fontsize: Optional[float] = None
    tick_labelsize: Optional[float] = None
    legend_loc: Optional[str] = None
    legend_fontsize: Optional[float] = None
    legend_framealpha: Optional[float] = None
    linewidth: Optional[float] = None
    colors: Optional[Tuple[str, ...]] = None
    spines: Optional[bool] = None  # False hides top/right spines

    def __post_init__(self):
        if not isinstance(self.name, str) or not self.name.strip():
            raise PresentationError(
                f"preset name must be a non-empty string, got "
                f"{self.name!r}."
            )
        object.__setattr__(self, "grid_alpha",
                           _validate_alpha("grid_alpha", self.grid_alpha))
        object.__setattr__(
            self, "legend_framealpha",
            _validate_alpha("legend_framealpha", self.legend_framealpha))
        for field_name in ("label_fontsize", "title_fontsize",
                           "tick_labelsize", "legend_fontsize",
                           "linewidth"):
            object.__setattr__(
                self, field_name,
                _validate_positive(field_name, getattr(self, field_name)))
        if self.legend_loc is not None and self.legend_loc not in _LEGEND_LOCS:
            raise PresentationError(
                f"legend_loc must be one of {_LEGEND_LOCS} or None, "
                f"got {self.legend_loc!r}."
            )
        if self.grid is not None and not isinstance(self.grid, bool):
            raise PresentationError(
                f"grid must be True, False or None, got {self.grid!r}."
            )
        if self.spines is not None and not isinstance(self.spines, bool):
            raise PresentationError(
                f"spines must be True, False or None, got {self.spines!r}."
            )
        if self.colors is not None:
            colors = tuple(str(c) for c in self.colors)
            if not colors or any(not c for c in colors):
                raise PresentationError(
                    f"colors must be a non-empty sequence of color "
                    f"strings or None, got {self.colors!r}."
                )
            object.__setattr__(self, "colors", colors)


PRESETS = {
    "default": StylePreset(name="default"),
    "presentation": StylePreset(
        name="presentation", label_fontsize=14.0, title_fontsize=16.0,
        tick_labelsize=12.0, legend_fontsize=12.0, linewidth=2.5,
    ),
    "print": StylePreset(
        name="print", grid=False, label_fontsize=11.0,
        title_fontsize=12.0, tick_labelsize=10.0, legend_fontsize=10.0,
        linewidth=1.5,
    ),
    "colorblind": StylePreset(
        name="colorblind", colors=_COLORBLIND_COLORS,
        label_fontsize=12.0, tick_labelsize=11.0, legend_fontsize=11.0,
        linewidth=2.0,
    ),
    "minimal": StylePreset(
        name="minimal", grid=False, spines=False, tick_labelsize=10.0,
    ),
}


def available_presets():
    """Return the sorted tuple of registered preset names."""
    return tuple(sorted(PRESETS))


def get_preset(name):
    """Resolve a preset name (or pass through a StylePreset)."""
    if isinstance(name, StylePreset):
        return name
    if name in PRESETS:
        return PRESETS[name]
    raise PresentationError(
        f"Unknown preset {name!r}; available presets: "
        f"{', '.join(available_presets())}."
    )


def apply_preset(ax, preset, *, include_grid=True):
    """Apply appearance settings from a preset (name or StylePreset).

    Affects the axes' fonts, tick label sizes, spines, grid (unless
    ``include_grid=False``, used by :func:`plot_series` where merged
    AxisControls own the grid), the colour cycle for subsequently
    plotted lines, and an existing legend's fontsize/framealpha
    (``legend_loc`` applies when :func:`plot_series` creates the
    legend). Returns the Axes.
    """
    preset = get_preset(preset)
    if preset.colors is not None:
        ax.set_prop_cycle(color=list(preset.colors))
    if preset.label_fontsize is not None:
        ax.xaxis.label.set_fontsize(preset.label_fontsize)
        ax.yaxis.label.set_fontsize(preset.label_fontsize)
    if preset.title_fontsize is not None:
        ax.title.set_fontsize(preset.title_fontsize)
    if preset.tick_labelsize is not None:
        ax.tick_params(axis="both", labelsize=preset.tick_labelsize)
    if preset.spines is not None:
        for side in ("top", "right"):
            ax.spines[side].set_visible(preset.spines)
    if include_grid and preset.grid is not None:
        if preset.grid:
            ax.grid(True, alpha=float(
                0.3 if preset.grid_alpha is None else preset.grid_alpha))
        else:
            ax.grid(False)
    legend = ax.get_legend()
    if legend is not None:
        if preset.legend_fontsize is not None:
            for text in legend.get_texts():
                text.set_fontsize(preset.legend_fontsize)
        if preset.legend_framealpha is not None:
            legend.get_frame().set_alpha(preset.legend_framealpha)
        # legend_loc is a creation-time property in Matplotlib; it is
        # applied by plot_series when it draws the legend and is not
        # retrofitted onto an existing legend here.
    return ax


_EXPORT_FORMATS = ("png", "svg", "pdf")


def export_figure(fig, path, *, format=None, dpi=None, bbox_inches=None):
    """Export a figure to ``path`` with validated format/dpi/bbox.

    Format is inferred from the extension (``.png``/``.svg``/``.pdf``)
    unless ``format`` is given; a conflicting explicit format is an
    error, never a silent override. Parent directories are created.
    Returns the :class:`pathlib.Path` written. This is generic
    standalone export only; existing preset exports
    (``run_artifacts.save_figure`` callers) are unchanged.
    """
    target = Path(path)
    suffix = target.suffix.lower().lstrip(".")
    if format is not None:
        fmt = str(format).lower().lstrip(".")
        if fmt not in _EXPORT_FORMATS:
            raise PresentationError(
                f"export format must be one of {_EXPORT_FORMATS}, got "
                f"{format!r}."
            )
        if suffix and suffix != fmt:
            raise PresentationError(
                f"export format {fmt!r} conflicts with path extension "
                f"{suffix!r} ({target}); refusing to silently choose."
            )
    elif suffix in _EXPORT_FORMATS:
        fmt = suffix
    else:
        raise PresentationError(
            f"cannot infer export format from {target}; supported "
            f"extensions: {', '.join(_EXPORT_FORMATS)}. Pass "
            f"format= explicitly."
        )
    if dpi is not None:
        dpi_value = float(dpi)
        if not np.isfinite(dpi_value) or dpi_value <= 0:
            raise PresentationError(
                f"dpi must be a positive finite number or None, got "
                f"{dpi!r}."
            )
        dpi = dpi_value
    if bbox_inches is not None and bbox_inches != "tight":
        raise PresentationError(
            f"bbox_inches must be None or 'tight', got {bbox_inches!r}."
        )
    if target.parent and str(target.parent) not in ("", "."):
        os.makedirs(target.parent, exist_ok=True)
    fig.savefig(target, format=fmt, dpi=dpi, bbox_inches=bbox_inches)
    return target


def plot_series(series, x_name, y_name, *, y2_name=None, controls=None,
                preset=None, ax=None, label=None, y2_label=None,
                color=None, linewidth=None, y2_color=None,
                y2_linewidth=None, save_path=None):
    """Plot prepared generic series ``y_name`` vs ``x_name``, optionally
    with one secondary series ``y2_name`` on a twin axis.

    Parameters
    ----------
    series : mapping of str -> 1-D numeric sequence
        Already-prepared data. Never mutated.
    x_name, y_name : str or sequence of str
        Horizontal series name and primary vertical series name(s).
        Multiple y series are overlaid on the primary Axes.
    y2_name : str, optional
        Single secondary series plotted (dashed by convention, as in
        the openMotor counterpart) on ``ax.twinx()``.
    controls : AxisControls, optional
        Defaults preserve existing preset behaviour (linear, automatic
        limits/ticks, grid on alpha 0.3, labels from the series names).
    preset : str or StylePreset, optional
        Appearance preset (PLOT-02; see :data:`PRESETS`). Explicit
        ``controls``/line kwargs take precedence over the preset;
        preset grid settings are used only where the corresponding
        AxisControls field is unset (``grid=None``) or still at its
        0.3 default (``grid_alpha``). ``None`` = PLOT-01 behaviour.
    ax : matplotlib Axes, optional
        Draw here instead of creating a figure. The twin axis, if
        requested, is created from this Axes.
    label, y2_label : str or mapping, optional
        Legend label(s) for the primary / secondary series; series
        names are used for secondary and multi-series primary plots.
    color, linewidth, y2_color, y2_linewidth : optional
        Line styling for the primary / secondary series.
    save_path : str, optional
        Save via ``srm_1d.run_artifacts.save_figure`` (unchanged
        PLOT-01 behaviour; use :func:`export_figure` for validated
        format/dpi/bbox export).

    Returns
    -------
    (fig, ax), or (fig, ax, ax2) when ``y2_name`` is given (ax2 is
    the twin Axes). The two-value return preserves PLOT-01 callers.
    Raises :class:`PresentationError` (a ``ValueError``) before
    drawing anything when inputs/controls are incompatible.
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
    if y2_name is not None and not isinstance(y2_name, str):
        raise PresentationError(
            f"y2_name must be a single series name or None, got "
            f"{y2_name!r}; only one secondary series is supported."
        )

    if controls is None:
        controls = AxisControls()
    resolved_preset = get_preset(preset) if preset is not None else None

    # Validate everything before creating/drawing on any Axes, so a
    # rejected call leaves no partial figure behind.
    x, _ = resolve_series(series, x_name, y_names[0])
    y_arrays = []
    for name in y_names:
        _, y = resolve_series(series, x_name, name)
        y_arrays.append(y)
    y2_array = None
    if y2_name is not None:
        y2_array = _as_series_array(series, y2_name, "y2")
        if y2_array.shape != x.shape:
            raise PresentationError(
                f"Incompatible series: x series {x_name!r} has length "
                f"{x.size} but y2 series {y2_name!r} has length "
                f"{y2_array.size}; both must have the same length."
            )
    _check_log_values(x, controls.xscale, "x", x_name)
    for name, y in zip(y_names, y_arrays):
        _check_log_values(y, controls.yscale, "y", name)
    if y2_array is not None:
        _check_log_values(y2_array, controls.y2scale, "y2", y2_name)

    own_fig = ax is None
    if own_fig:
        fig, ax = plt.subplots()
    else:
        fig = ax.get_figure()

    if resolved_preset is not None and resolved_preset.colors is not None:
        # Colour cycle only: explicit per-line colours still win.
        ax.set_prop_cycle(color=list(resolved_preset.colors))
    effective_linewidth = linewidth
    if effective_linewidth is None and resolved_preset is not None:
        effective_linewidth = resolved_preset.linewidth
    effective_y2_linewidth = y2_linewidth
    if effective_y2_linewidth is None and resolved_preset is not None:
        effective_y2_linewidth = resolved_preset.linewidth

    labels = {}
    if isinstance(label, Mapping):
        labels = dict(label)
    for i, (name, y) in enumerate(zip(y_names, y_arrays)):
        line_label = labels.get(name)
        if line_label is None and (not single_y or y2_name is not None):
            # Multi-series plots, and plots with a secondary series
            # (combined legend), label lines by series name.
            line_label = name
        if line_label is None and label and not isinstance(label, Mapping):
            line_label = label
        kwargs = {}
        if line_label is not None:
            kwargs["label"] = line_label
        if color is not None:
            kwargs["color"] = color if single_y else list(color)[i] \
                if isinstance(color, Sequence) and not isinstance(color, str) else color
        if effective_linewidth is not None:
            kwargs["linewidth"] = effective_linewidth
        ax.plot(x, y, **kwargs)

    ax2 = None
    handles = list(ax.get_legend_handles_labels()[0])
    legend_labels = list(ax.get_legend_handles_labels()[1])
    if y2_array is not None:
        ax2 = ax.twinx()
        y2_kwargs = {"linestyle": "--", "label": y2_label or y2_name}
        if y2_color is not None:
            y2_kwargs["color"] = y2_color
        if effective_y2_linewidth is not None:
            y2_kwargs["linewidth"] = effective_y2_linewidth
        ax2.plot(x, y2_array, **y2_kwargs)
        handles.extend(ax2.get_legend_handles_labels()[0])
        legend_labels.extend(ax2.get_legend_handles_labels()[1])

    if not single_y or ax2 is not None:
        # Draw on the primary Axes; include twin handles when present.
        legend_kwargs = {"loc": "best"}
        if resolved_preset is not None:
            if resolved_preset.legend_loc is not None:
                legend_kwargs["loc"] = resolved_preset.legend_loc
            if resolved_preset.legend_fontsize is not None:
                legend_kwargs["fontsize"] = resolved_preset.legend_fontsize
            if resolved_preset.legend_framealpha is not None:
                legend_kwargs["framealpha"] = resolved_preset.legend_framealpha
        ax.legend(handles, legend_labels, **legend_kwargs)

    # Preset grid settings fill only unset AxisControls fields:
    # grid=None takes the preset grid; grid_alpha still at its 0.3
    # default takes the preset alpha. Explicit controls always win.
    if resolved_preset is not None and (
        resolved_preset.grid is not None
        or resolved_preset.grid_alpha is not None
    ):
        merged_grid = controls.grid
        if merged_grid is None:
            merged_grid = resolved_preset.grid
        merged_alpha = controls.grid_alpha
        if merged_alpha == 0.3 and resolved_preset.grid_alpha is not None:
            merged_alpha = resolved_preset.grid_alpha
        if merged_grid != controls.grid or merged_alpha != controls.grid_alpha:
            controls = replace(controls, grid=merged_grid,
                               grid_alpha=merged_alpha)

    # Labels default to the series names (unchanged preset behaviour:
    # xlabel is the horizontal coordinate, ylabel the vertical one).
    effective = controls
    if effective.xlabel is None or effective.ylabel is None:
        effective = AxisControls(
            xscale=controls.xscale, yscale=controls.yscale,
            y2scale=controls.y2scale,
            xlim=controls.xlim, ylim=controls.ylim, y2lim=controls.y2lim,
            xlabel=controls.xlabel if controls.xlabel is not None else str(x_name),
            ylabel=controls.ylabel if controls.ylabel is not None else (
                str(y_names[0]) if single_y else ""
            ),
            y2label=controls.y2label,
            title=controls.title, grid=controls.grid,
            grid_alpha=controls.grid_alpha,
            xticks=controls.xticks, yticks=controls.yticks,
            y2ticks=controls.y2ticks,
        )
    apply_controls(ax, effective, x_values=x, y_values=y_arrays,
                   x_name=str(x_name),
                   y_name=str(y_names[0]) if single_y else "<y series>")
    if ax2 is not None:
        if effective.y2label is None:
            effective = AxisControls(
                xscale=effective.xscale, yscale=effective.yscale,
                y2scale=effective.y2scale,
                xlim=effective.xlim, ylim=effective.ylim,
                y2lim=effective.y2lim,
                xlabel=effective.xlabel, ylabel=effective.ylabel,
                y2label=str(y2_name),
                title=effective.title, grid=effective.grid,
                grid_alpha=effective.grid_alpha,
                xticks=effective.xticks, yticks=effective.yticks,
                y2ticks=effective.y2ticks,
            )
        apply_secondary_controls(ax2, effective, y2_values=y2_array,
                                 y2_name=str(y2_name))

    if resolved_preset is not None:
        # Fonts/spines/legend restyle; grid already merged above.
        apply_preset(ax, resolved_preset, include_grid=False)
        if ax2 is not None:
            apply_preset(ax2, resolved_preset, include_grid=False)

    if own_fig:
        fig.tight_layout()
    if save_path:
        from srm_1d.run_artifacts import save_figure

        save_figure(fig, save_path)
    if ax2 is not None:
        return fig, ax, ax2
    return fig, ax
