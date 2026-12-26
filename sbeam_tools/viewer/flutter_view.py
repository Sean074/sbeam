"""V-g and V-f curves of a SOL 145 result (#149): figures only, no Streamlit.

The curves are the result's branches (a root followed over speed by continuity,
``sbeam.solver.sol145.follow_branches``), not the summary's POINT numbers, which change
where two roots pass each other in frequency.
"""
from __future__ import annotations

import plotly.graph_objects as go
from plotly.subplots import make_subplots

from sbeam.solver.sol145 import FlutterCurve, Sol145Result

#: Damping axis limits: a heavily damped root would otherwise flatten every other curve
_G_RANGE = (-0.5, 0.2)


def curve_label(curve: FlutterCurve) -> str:
    return f"Mach {curve.mach:g}, density ratio {curve.density_ratio:g}"


def branch_name(curve: FlutterCurve, branch: int) -> str:
    """A curve is named by the frequency of its first listed root, or as a real root."""
    first = curve.branch(branch)[0]
    return "real root" if first.is_real else f"{first.frequency:.3g} Hz"


def build_vg_vf_figure(result: Sol145Result, curve: FlutterCurve) -> go.Figure:
    """Damping and frequency against velocity, one line per branch, crossings marked."""
    fig = make_subplots(rows=2, cols=1, shared_xaxes=True, vertical_spacing=0.06)
    vref = result.vref
    for b in range(curve.n_branches):
        rows = curve.branch(b)
        v = [r.velocity / vref for r in rows]
        name = branch_name(curve, b)
        dash = "dot" if rows[0].is_real else "solid"
        common = dict(mode="lines+markers", name=name, legendgroup=str(b),
                      line=dict(dash=dash), marker=dict(size=4))
        fig.add_trace(go.Scatter(x=v, y=[r.damping for r in rows], **common), row=1, col=1)
        fig.add_trace(go.Scatter(x=v, y=[r.frequency for r in rows], showlegend=False,
                                 **common), row=2, col=1)
    if curve.crossings:
        fig.add_trace(go.Scatter(
            x=[c.velocity / vref for c in curve.crossings], y=[0.0] * len(curve.crossings),
            mode="markers", name="crossing",
            marker=dict(symbol="x", size=11, color="black"),
            text=[f"{c.kind.lower()} {c.direction.lower()}: {c.velocity / vref:.5g}, "
                  f"{c.frequency:.4g} Hz" for c in curve.crossings],
            hoverinfo="text"), row=1, col=1)
        fig.add_trace(go.Scatter(
            x=[c.velocity / vref for c in curve.crossings],
            y=[c.frequency for c in curve.crossings], mode="markers", showlegend=False,
            marker=dict(symbol="x", size=11, color="black"), hoverinfo="skip"),
            row=2, col=1)
    span = [curve.velocities[0] / vref, curve.velocities[-1] / vref]
    fig.add_trace(go.Scatter(x=span, y=[0.0, 0.0], mode="lines", showlegend=False,
                             line=dict(color="grey", width=1), hoverinfo="skip"),
                  row=1, col=1)
    fig.update_yaxes(title_text="damping g", range=list(_G_RANGE), row=1, col=1)
    fig.update_yaxes(title_text="frequency (Hz)", row=2, col=1)
    fig.update_xaxes(title_text="velocity" + ("" if vref == 1.0 else " / VREF"),
                     row=2, col=1)
    fig.update_layout(title=f"Flutter, PK method: {curve_label(curve)}", height=640,
                      margin=dict(l=60, r=20, t=50, b=50))
    return fig


def crossing_rows(result: Sol145Result, curve: FlutterCurve) -> list[dict[str, object]]:
    """The crossings of one curve as table rows."""
    return [{"kind": c.kind.lower(), "sense": c.direction.lower(),
             "velocity": c.velocity / result.vref, "frequency (Hz)": c.frequency,
             "between": c.v_below / result.vref, "and": c.v_above / result.vref}
            for c in curve.crossings]
