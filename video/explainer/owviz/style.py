"""Shared look for the oddball-worlds explainer (palette, type scale, chips, cards, titles), after hytale-rl's hrlviz.

Colours have FIXED meanings in every scene:
    DATA   grey      every raw TESS measurement (10-minute points)
    AVG    orange    averages of the data (and the measured result)
    STAR   coral     a red dwarf star;  SUN gold-white = a Sun-like star
    OURS   teal      our search;        THEIRS sky blue = the published search
    FAKE   violet    things we made: injected fake planets, scrambled copies, noise expectations
    GOOD   green     recovered / confirmed;  BAD red = rejected / false
    HI     pale yellow  pointers and highlights only (never data)
Type sizes are manim font_size on the 8-unit-tall frame; caps are ~1.31 x size px at 1080p (hrlviz measurement):
T_TITLE 60 -> 79 px, T_CAPTION 34 -> 45 px, T_BODY 28 -> 37 px, T_SMALL 22 -> 29 px. Nothing below T_SMALL except
the source footnote. The bottom 1.35 units are reserved for the burned-in captions (keep content above y = -2.65).
"""
from __future__ import annotations

from manim import (DOWN, LEFT, RIGHT, UP, UR, Circle, FadeIn, FadeOut, LaggedStart, Line, Rectangle,
                   RoundedRectangle, Scene, Text, VGroup)

BG = "#0B1020"
PANEL = "#151C2E"
PANEL_EDGE = "#2A3550"
INK = "#EEF2F7"
MUTED = "#8A96AB"
FAINT = "#2B3650"
DATA = "#A3ADBE"
AVG = "#FFA53D"
STAR = "#FF7A4D"
STAR_CORE = "#FFB08A"
SUN = "#FFE7A3"
PLANET = "#141A2A"
OURS = "#2FD3C1"
THEIRS = "#6AA9FF"
FAKE = "#B48CFF"
GOOD = "#7BE07B"
BAD = "#FF5A6E"
HI = "#FFE36E"

FONT = "Space Grotesk"
MONO = "JetBrains Mono"
T_TITLE, T_H2, T_CAPTION, T_BODY, T_SMALL, T_FOOT = 60, 44, 34, 28, 22, 18
BIG_NUM = 72
CAPTION_TOP = -2.65   # content must stay above this (captions live below)


def text(s: str, size: float = T_BODY, color: str = INK, weight: str = "NORMAL", mono: bool = False, **kw) -> Text:
    return Text(s, font=MONO if mono else FONT, font_size=size, color=color, weight=weight, **kw)


def bold(s: str, size: float = T_BODY, color: str = INK, **kw) -> Text:
    return text(s, size, color, weight="BOLD", **kw)


def num(s: str, size: float = T_BODY, color: str = INK, **kw) -> Text:
    return text(s, size, color, weight="BOLD", mono=True, **kw)


def lines(*rows: str, size: float = T_BODY, color: str = INK, buff: float = 0.14, weight: str = "NORMAL"):
    g = VGroup(*[text(r, size, color, weight=weight) for r in rows]).arrange(DOWN, buff=buff, aligned_edge=LEFT)
    return g


def card(width: float, height: float, color: str = PANEL, edge: str = PANEL_EDGE, radius: float = 0.18):
    return RoundedRectangle(width=width, height=height, corner_radius=radius, fill_color=color, fill_opacity=0.95,
                            stroke_color=edge, stroke_width=2)


def chip(label: str, color: str, size: float = T_SMALL, ink: str = BG) -> VGroup:
    t = bold(label, size, color=ink)
    box = RoundedRectangle(width=t.width + 0.4, height=t.height + 0.24, corner_radius=0.12, fill_color=color,
                           fill_opacity=1.0, stroke_width=0)
    t.move_to(box)
    return VGroup(box, t)


def data_chip(what: str) -> VGroup:
    """Top-right tag on every plot of real data: 'REAL TESS DATA · <star> · <when>'."""
    return chip(f"REAL TESS DATA · {what}", GOOD).to_corner(UR, buff=0.4)


def illus_chip(what: str = "ILLUSTRATION") -> VGroup:
    """Top-right tag on schematic drawings that could be mistaken for data."""
    return chip(what, MUTED).to_corner(UR, buff=0.4)


def title(s: str, kicker: str = "", color: str = INK) -> VGroup:
    t = bold(s, T_TITLE, color)
    if not kicker:
        return VGroup(t)
    k = text(kicker.upper(), T_SMALL, HI, weight="BOLD", mono=True)
    k.next_to(t, UP, buff=0.2).align_to(t, LEFT)
    return VGroup(k, t)


def title_tl(s: str, kicker: str = "") -> VGroup:
    return title(s, kicker).scale(0.72).to_corner(UP + LEFT, buff=0.45)


def label_card(s: str, color: str = INK, accent: str = HI, size: float = T_BODY) -> VGroup:
    """Callout: text on a dark card with a coloured bar on the left."""
    rows = s.split("\n")
    t = lines(*rows, size=size, color=color, weight="BOLD")
    box = card(t.width + 0.7, t.height + 0.4, radius=0.12)
    t.move_to(box).shift(RIGHT * 0.07)
    bar = Rectangle(width=0.08, height=box.height - 0.16, fill_color=accent, fill_opacity=1,
                    stroke_width=0).move_to(box.get_left() + RIGHT * 0.17)
    return VGroup(box, bar, t)


def stat_tile(value: str, label: str, color: str = INK, width: float = 3.6, label_size: float = T_SMALL) -> VGroup:
    v = num(value, BIG_NUM, color)
    lab = lines(*label.split("\n"), size=label_size, color=MUTED, buff=0.08)
    for r in lab:
        r.set_x(0)
    lab.next_to(v, DOWN, buff=0.22)
    inner = VGroup(v, lab)
    box = card(max(width, inner.width + 0.6), inner.height + 0.6)
    inner.move_to(box)
    return VGroup(box, inner)


def footnote(s: str) -> Text:
    """Source line, just above the caption area."""
    return text(s, T_FOOT, MUTED).move_to([0, CAPTION_TOP + 0.18, 0])


def red_dwarf(r: float) -> VGroup:
    glow = VGroup(*[Circle(radius=r * (1 + 0.09 * i), stroke_width=0, fill_color=STAR,
                           fill_opacity=0.10 - 0.02 * i) for i in range(1, 5)])
    body = Circle(radius=r, stroke_width=0, fill_color=STAR, fill_opacity=1)
    core = Circle(radius=r * 0.62, stroke_width=0, fill_color=STAR_CORE, fill_opacity=0.35)
    return VGroup(glow, body, core)


def sun_star(r: float) -> VGroup:
    glow = VGroup(*[Circle(radius=r * (1 + 0.06 * i), stroke_width=0, fill_color=SUN,
                           fill_opacity=0.10 - 0.02 * i) for i in range(1, 5)])
    body = Circle(radius=r, stroke_width=0, fill_color=SUN, fill_opacity=1)
    return VGroup(glow, body)


def planet(r: float) -> Circle:
    return Circle(radius=r, stroke_color="#5B6B8C", stroke_width=2, fill_color=PLANET, fill_opacity=1)


class Base(Scene):
    def setup(self):
        self.camera.background_color = BG


def fade_all(scene: Scene, run_time: float = 0.45):
    if scene.mobjects:
        scene.play(*[FadeOut(m) for m in scene.mobjects], run_time=run_time)


def stagger_in(*mobs, lag: float = 0.2, run_time: float = 0.8, shift=0.15 * UP):
    return LaggedStart(*[FadeIn(m, shift=shift) for m in mobs], lag_ratio=lag, run_time=run_time)


def underline(m, color: str = HI, buff: float = 0.08):
    return Line(m.get_corner(DOWN + LEFT) + DOWN * buff, m.get_corner(DOWN + RIGHT) + DOWN * buff,
                color=color, stroke_width=5)
