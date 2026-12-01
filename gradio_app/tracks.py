#!/usr/bin/env python3
"""
Track Visualization Module
===========================
Interactive (Plotly) REF vs ALT views of the top ranked tracks around a variant,
from cached NTv3 track profiles. Tracks follow the ranking in analysis.py, so
they match the bar chart.
"""

from typing import Optional, Dict, List

import numpy as np
import plotly.graph_objects as go
from plotly.subplots import make_subplots

# Increase/decrease palette; analysis.py uses the same colours for the bar chart
_CLR_REF = "#777777"  # REF line
_CLR_ALT = "#222222"  # ALT line
_CLR_VARIANT = "#333333"  # variant position line
_FILL_GAIN = "rgba(215, 48, 39, 0.30)"  # #d73027: signal increase (ALT > REF)
_FILL_LOSS = "rgba(33, 102, 172, 0.30)"  # #2166ac: signal decrease (ALT < REF)
PLOT_SPAN_BP = 1024  # signal sent to the browser: +/- 1 kb around the variant


def _profiles_or_last(profiles):
    if profiles is None:
        from inference import _LAST_TRACK_PROFILES
        return _LAST_TRACK_PROFILES
    return profiles


def plotted_tracks(ranked_tracks: List[Dict], max_tracks: int = 50) -> List[Dict]:
    """Tracks kept for the region view: the top max_tracks, plus every BED track (21, small)."""
    top = ranked_tracks[:max_tracks]
    return top + [t for t in ranked_tracks[max_tracks:] if t["track_type"] == "BED"]


def slim_profiles(profiles: Dict, ranked_tracks: List[Dict], max_tracks: int = 50) -> Dict:
    """Copy of *profiles* holding only the plotted tracks' columns (~MBs instead of ~360 MB)."""
    slim = dict(profiles)
    for kind, key in (("BED", "bed"), ("BigWig", "bw")):
        names = profiles[f"{key}_names" if key == "bed" else "bigwig_names"]
        ref, alt = profiles.get(f"{key}_ref"), profiles.get(f"{key}_alt")
        wanted = [t["track_id"] for t in plotted_tracks(ranked_tracks, max_tracks) if t["track_type"] == kind]
        idx = [names.index(t) for t in wanted if t in names]
        slim["bed_names" if key == "bed" else "bigwig_names"] = [names[i] for i in idx]
        if ref is not None:
            slim[f"{key}_ref"], slim[f"{key}_alt"] = ref[:, idx], alt[:, idx]
    return slim


def get_track_view_bounds(profiles: Optional[Dict] = None) -> Dict[str, Optional[int]]:
    """Return the symmetric track-view bounds available for *profiles* (default: last variant run)."""
    profiles = _profiles_or_last(profiles)
    if not profiles:
        return {"max_radius": None, "window_start": None, "window_end": None}

    pos = int(profiles["pos"])
    vcenter = int(profiles["variant_center"])
    candidate_radii: List[int] = []

    for prefix in ("bed", "bw"):
        if profiles.get(f"{prefix}_ref") is None:
            continue
        track_len = profiles.get(f"{prefix}_track_len")
        track_start = profiles.get(f"{prefix}_track_start")
        if track_len is None or track_start is None:
            continue

        left_radius = max(0, int(vcenter - int(track_start)))
        right_radius = max(0, int(int(track_start) + int(track_len) - 1 - vcenter))
        candidate_radii.append(min(left_radius, right_radius))

    if not candidate_radii:
        return {"max_radius": None, "window_start": None, "window_end": None}

    max_radius = max(8, int(min(candidate_radii)))
    return {
        "max_radius": max_radius,
        "window_start": pos - max_radius,
        "window_end": pos + max_radius,
    }


def _align_alt(alt: np.ndarray, track_start: int, vcenter: int, ref_len: int, alt_len: int) -> np.ndarray:
    """ALT values on reference coordinates.

    Downstream of an indel the ALT sequence is shifted by the length change, so
    slot i there holds the ALT value of slot i - (ref_len - alt_len). Deleted
    or inserted letters get NaN.
    """
    shift = ref_len - alt_len
    if shift == 0:
        return alt
    t = np.arange(len(alt)) + track_start  # reference position of each slot, in tokens
    out = np.full(len(alt), np.nan, dtype=np.float32)
    shared = t < vcenter + min(ref_len, alt_len)
    out[shared] = alt[shared]
    downstream = np.flatnonzero(t >= vcenter + ref_len)
    src = downstream - shift
    ok = (src >= 0) & (src < len(alt))
    out[downstream[ok]] = alt[src[ok]]
    return out


def generate_region_tracks_plot(
    ranked_tracks: Optional[List[Dict]] = None,
    visible_radius_bp: int = 128,
    max_ranked_tracks: int = 10,
    profiles: Optional[Dict] = None,
) -> Optional[go.Figure]:
    """Interactive REF vs ALT view of the top ranked tracks around the variant.

    Opens at +/- visible_radius_bp; the browser zooms and pans out to +/- PLOT_SPAN_BP.
    profiles defaults to the last variant run in this process.
    """
    profiles = _profiles_or_last(profiles)
    if not profiles or not ranked_tracks:
        return None
    pos, vcenter = int(profiles["pos"]), int(profiles["variant_center"])

    rows = []
    for item in ranked_tracks[: max(1, int(max_ranked_tracks))]:
        key = "bed" if item["track_type"] == "BED" else "bw"
        names = profiles["bed_names" if key == "bed" else "bigwig_names"]
        if profiles.get(f"{key}_ref") is None or item["track_id"] not in names:
            continue
        j = names.index(item["track_id"])
        start = int(profiles[f"{key}_track_start"])
        x = np.arange(start, start + int(profiles[f"{key}_track_len"])) + pos - vcenter
        near = np.abs(x - pos) <= PLOT_SPAN_BP
        alt = _align_alt(np.asarray(profiles[f"{key}_alt"][:, j], dtype=np.float32), start, vcenter,
                         len(profiles["ref"]), len(profiles["alt"]))
        ref = np.asarray(profiles[f"{key}_ref"][near, j], dtype=np.float32)
        rows.append((item, int(x[near][0]), ref, alt[near]))
    if not rows:
        return None
    rows.sort(key=lambda row: row[0]["track_type"] != "BED")  # BED tracks first

    titles = [f"{item['display_name']} · Δ {item['delta']:+.3f}" for item, *_ in rows]
    fig = make_subplots(rows=len(rows), cols=1, shared_xaxes=True, subplot_titles=titles,
                        vertical_spacing=min(0.05, 0.35 / len(rows)))
    for r, (_, x0, ref, alt) in enumerate(rows, start=1):
        first = r == 1
        x = dict(x0=x0, dx=1)  # positions are consecutive: send the start, not every x
        # Shade ALT above REF red and below REF blue: each fill runs to the REF trace before it.
        for trace in (
            go.Scatter(**x, y=ref, name="REF", legendgroup="ref", showlegend=first,
                       line=dict(color=_CLR_REF, width=1, dash="dash"), hovertemplate="REF %{y:.3f}<extra></extra>"),
            go.Scatter(**x, y=np.maximum(alt, ref), name="Increase (ALT > REF)", legendgroup="up", showlegend=first,
                       fill="tonexty", fillcolor=_FILL_GAIN, line=dict(width=0), hoverinfo="skip"),
            go.Scatter(**x, y=ref, legendgroup="down", showlegend=False, line=dict(width=0), hoverinfo="skip"),
            go.Scatter(**x, y=np.minimum(alt, ref), name="Decrease (ALT < REF)", legendgroup="down", showlegend=first,
                       fill="tonexty", fillcolor=_FILL_LOSS, line=dict(width=0), hoverinfo="skip"),
            go.Scatter(**x, y=alt, name="ALT", legendgroup="alt", showlegend=first,
                       line=dict(color=_CLR_ALT, width=1.2), hovertemplate="ALT %{y:.3f}<extra></extra>"),
        ):
            fig.add_trace(trace, row=r, col=1)

    fig.update_annotations(x=0, xanchor="left", font_size=12)  # subplot titles, left-aligned
    fig.add_vline(x=pos, line=dict(color=_CLR_VARIANT, width=1, dash="dot"), row="all", col=1)
    fig.update_yaxes(range=[0, 1.05], tickvals=[0, 0.5, 1], showgrid=False, fixedrange=True)
    fig.update_xaxes(range=[pos - visible_radius_bp, pos + visible_radius_bp], tickformat=",d", showgrid=False)
    fig.update_xaxes(title_text=f"Position on {profiles['chrom']} (drag to zoom, double-click to reset)",
                     row=len(rows), col=1)
    fig.update_layout(
        title=dict(text=f"{profiles['chrom']}:{pos:,} {profiles['ref']}>{profiles['alt']} · NT track score (0–1)",
                   x=0, font_size=14),
        template="plotly_white",
        height=110 + 120 * len(rows),
        margin=dict(l=40, r=10, t=90, b=50),
        # Legend clicks off: hiding REF would detach the shading from it.
        legend=dict(orientation="h", x=1, xanchor="right", y=1, yanchor="bottom", font_size=11,
                    itemclick=False, itemdoubleclick=False),
        hovermode="x unified",
    )
    return fig
