"""Simple drawn icons for the illustration parts (always shown with an ILLUSTRATION chip where they could be read as
data): TESS, a desktop PC, a star field, a binary pair, a pixel grid, a lock."""
from __future__ import annotations

import numpy as np
from manim import (DOWN, LEFT, RIGHT, UP, Arc, Circle, Dot, Ellipse, Line, Polygon, Rectangle, RoundedRectangle,
                   VGroup)

from . import style as S


def starfield(n=140, seed=3, x=(-7.1, 7.1), y=(-4, 4), r=(0.008, 0.03)):
    rng = np.random.default_rng(seed)
    g = VGroup()
    for _ in range(n):
        g.add(Dot([rng.uniform(*x), rng.uniform(*y), 0], radius=float(rng.uniform(*r)), color=S.INK,
                  fill_opacity=float(rng.uniform(0.25, 0.8))))
    return g


def tess(scale=1.0):
    body = RoundedRectangle(width=1.3, height=0.9, corner_radius=0.08, fill_color=S.PANEL, fill_opacity=1,
                            stroke_color=S.MUTED, stroke_width=2)
    cams = VGroup()
    for i in range(4):
        tube = RoundedRectangle(width=0.27, height=0.62, corner_radius=0.05, fill_color="#20283C", fill_opacity=1,
                                stroke_color=S.MUTED, stroke_width=2)
        lens = Circle(radius=0.1, fill_color="#3A6EA8", fill_opacity=1, stroke_width=0)
        lens.move_to(tube.get_top() + DOWN * 0.14)
        cams.add(VGroup(tube, lens).move_to([-0.48 + 0.32 * i, 0.72, 0]))
    panels = VGroup()
    for sgn in (-1, 1):
        p = Rectangle(width=1.5, height=0.62, fill_color="#1E3566", fill_opacity=1, stroke_color=S.THEIRS,
                      stroke_width=1.5)
        grid = VGroup(*[Line(p.get_top() + RIGHT * (k * 0.3 - 0.6), p.get_bottom() + RIGHT * (k * 0.3 - 0.6),
                             color=S.THEIRS, stroke_width=1, stroke_opacity=0.6) for k in range(1, 5)])
        arm = Line([sgn * 0.65, 0, 0], [sgn * 0.85, 0, 0], color=S.MUTED, stroke_width=3)
        panels.add(VGroup(arm, VGroup(p, grid).move_to([sgn * 1.6, 0, 0])))
    return VGroup(panels, body, cams).scale(scale)


def pc(scale=1.0, screen_fill="#101830"):
    screen = RoundedRectangle(width=2.6, height=1.65, corner_radius=0.08, fill_color=screen_fill, fill_opacity=1,
                              stroke_color=S.MUTED, stroke_width=3)
    stand = Polygon([-0.25, -0.83, 0], [0.25, -0.83, 0], [0.4, -1.15, 0], [-0.4, -1.15, 0], fill_color=S.FAINT,
                    fill_opacity=1, stroke_width=0)
    base = RoundedRectangle(width=1.3, height=0.1, corner_radius=0.04, fill_color=S.FAINT, fill_opacity=1,
                            stroke_width=0).move_to([0, -1.18, 0])
    # a tiny schematic light curve on the screen
    xs = np.linspace(-1.0, 1.0, 60)
    ys = 0.05 * np.sin(xs * 9) - 0.32 * ((np.abs(xs - 0.25) < 0.12).astype(float))
    from manim import VMobject
    curve = VMobject(stroke_color=S.AVG, stroke_width=3).set_points_as_corners([[a, b + 0.15, 0] for a, b in zip(xs, ys)])
    return VGroup(stand, base, screen, curve).scale(scale)


def binary(r1=0.32, r2=0.22, sep=0.9, c1=S.STAR, c2=S.STAR_CORE):
    a = Circle(radius=r1, fill_color=c1, fill_opacity=1, stroke_width=0).move_to(LEFT * sep * r2 / (r1 + r2) * 2)
    b = Circle(radius=r2, fill_color=c2, fill_opacity=1, stroke_width=0).move_to(RIGHT * sep * r1 / (r1 + r2) * 2)
    orbit = Ellipse(width=2 * sep * 1.05, height=0.6 * sep, stroke_color=S.MUTED, stroke_width=1.5,
                    stroke_opacity=0.6)
    return VGroup(orbit, a, b)


def pixel_grid(n=6, cell=0.42):
    g = VGroup()
    for i in range(n):
        for j in range(n):
            g.add(Rectangle(width=cell, height=cell, stroke_color=S.FAINT, stroke_width=1.5, fill_color=S.PANEL,
                            fill_opacity=1).move_to([(i - (n - 1) / 2) * cell, (j - (n - 1) / 2) * cell, 0]))
    return g


def lock(scale=1.0, color=S.HI):
    body = RoundedRectangle(width=0.8, height=0.62, corner_radius=0.08, fill_color=color, fill_opacity=1,
                            stroke_width=0)
    shackle = Arc(radius=0.27, start_angle=0, angle=np.pi, stroke_color=color, stroke_width=9).move_to(
        body.get_top() + UP * 0.2)
    hole = Dot(body.get_center() + UP * 0.04, radius=0.07, color=S.BG)
    return VGroup(shackle, body, hole).scale(scale)


def check(color=S.GOOD, s=0.3):
    return VGroup(Line([-s, 0, 0], [-s / 3, -s * 0.7, 0], color=color, stroke_width=8),
                  Line([-s / 3, -s * 0.7, 0], [s, s * 0.8, 0], color=color, stroke_width=8))


def disk_star(r=0.32):
    st = S.red_dwarf(r)
    disk = Ellipse(width=r * 6, height=r * 1.2, stroke_color="#C8A97E", stroke_width=5, stroke_opacity=0.8)
    return VGroup(disk, st)
