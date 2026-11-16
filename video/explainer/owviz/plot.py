"""Data plots in the shared style: axes with readable ticks, raw points as one antialiased PNG layer (thousands of
points render instantly), orange averages with error bars, and a left-to-right wipe reveal.

    from owviz import plot as P
    pl = P.Plot(x_range=(0, 26, 5), y_range=(-3, 5, 1), width=11.5, height=4.6, x_label="days", y_label="brightness change (%)")
    pts = pl.scatter(xs, ys, color=S.DATA, r_px=2.2, name="flare_s53")
    self.play(FadeIn(pl.frame)); P.wipe_in(self, pts, pl, run_time=2.5)
"""
from __future__ import annotations

import hashlib
import os
from pathlib import Path

import numpy as np
from manim import (DOWN, LEFT, RIGHT, UP, Axes, DashedLine, Dot, ImageMobject, Line, Rectangle, UpdateFromAlphaFunc,
                   VGroup, rate_functions)
from PIL import Image, ImageDraw

from . import style as S

PX_PER_UNIT = 1080 / 8.0
WORK = Path(os.environ.get("OW_OUT", Path.home() / "Projects/oddball-worlds/outputs/video/explainer_v1")) / "work" / "png"


class Plot(VGroup):
    def __init__(self, x_range, y_range, width=11.5, height=4.6, x_label="", y_label="", x_fmt="{:g}", y_fmt="{:g}",
                 grid=True, zero_line=True, tick_size=S.T_SMALL):
        super().__init__()
        self.xr, self.yr = x_range, y_range
        self.axes = Axes(x_range=list(x_range), y_range=list(y_range), x_length=width, y_length=height, tips=False,
                         axis_config=dict(color=S.MUTED, stroke_width=2, include_ticks=True, tick_size=0.05))
        # x axis line at the bottom edge, not at y = 0
        self.axes.x_axis.shift(self.axes.c2p(x_range[0], y_range[0]) - self.axes.c2p(x_range[0], 0))
        self.xt = VGroup(*[S.num(x_fmt.format(v), tick_size, S.MUTED).next_to(self.axes.c2p(v, y_range[0]), DOWN, 0.16)
                           for v in np.arange(x_range[0], x_range[1] + 1e-9, x_range[2])])
        self.yt = VGroup(*[S.num(y_fmt.format(v), tick_size, S.MUTED).next_to(self.axes.c2p(x_range[0], v), LEFT, 0.16)
                           for v in np.arange(y_range[0], y_range[1] + 1e-9, y_range[2])])
        self.grid = VGroup()
        if grid:
            for v in np.arange(y_range[0], y_range[1] + 1e-9, y_range[2]):
                if abs(v) < 1e-9:
                    continue
                self.grid.add(DashedLine(self.axes.c2p(x_range[0], v), self.axes.c2p(x_range[1], v), color=S.FAINT,
                                         stroke_width=1.2, dash_length=0.07))
        self.zero = VGroup()
        if zero_line and y_range[0] < 0 < y_range[1]:
            self.zero = Line(self.axes.c2p(x_range[0], 0), self.axes.c2p(x_range[1], 0), color=S.MUTED, stroke_width=2)
        self.xl = S.text(x_label, S.T_SMALL, S.INK).next_to(self.xt, DOWN, 0.16) if x_label else VGroup()
        self.yl = (S.text(y_label, S.T_SMALL, S.INK).rotate(np.pi / 2).next_to(self.yt, LEFT, 0.2)
                   if y_label else VGroup())
        self.frame = VGroup(self.grid, self.zero, self.axes, self.xt, self.yt, self.xl, self.yl)
        self.add(self.frame)

    def c2p(self, x, y):
        return self.axes.c2p(x, y)

    def box(self):
        """Scene-space (x0, y0, x1, y1) of the data area."""
        a = self.c2p(self.xr[0], self.yr[0])
        b = self.c2p(self.xr[1], self.yr[1])
        return a[0], a[1], b[0], b[1]

    def scatter(self, xs, ys, color=S.DATA, r_px=2.2, alpha=0.75, clip=True, ss=3) -> ImageMobject:
        """All points as one transparent PNG exactly over the data area (cached by content)."""
        x0, y0, x1, y1 = self.box()
        pad = 0.15
        W = int(round((x1 - x0 + 2 * pad) * PX_PER_UNIT))
        H = int(round((y1 - y0 + 2 * pad) * PX_PER_UNIT))
        xs, ys = np.asarray(xs, float), np.asarray(ys, float)
        if clip:
            ys = np.clip(ys, self.yr[0], self.yr[1])
            keep = (xs >= self.xr[0]) & (xs <= self.xr[1])
            xs, ys = xs[keep], ys[keep]
        key = hashlib.sha1(np.concatenate([xs, ys, [W, H, r_px, alpha, *self.xr, *self.yr]]).tobytes()
                           + color.encode()).hexdigest()[:16]
        WORK.mkdir(parents=True, exist_ok=True)
        path = WORK / f"pts_{key}.png"
        if not path.exists():
            im = Image.new("RGBA", (W * ss, H * ss), (0, 0, 0, 0))
            d = ImageDraw.Draw(im)
            rgb = tuple(int(color.lstrip("#")[i:i + 2], 16) for i in (0, 2, 4))
            fill = rgb + (int(255 * alpha),)
            sx = (x1 - x0) / (self.xr[1] - self.xr[0])
            sy = (y1 - y0) / (self.yr[1] - self.yr[0])
            px = ((xs - self.xr[0]) * sx + pad) * PX_PER_UNIT * ss
            py = (H - ((ys - self.yr[0]) * sy + pad) * PX_PER_UNIT) * ss
            rr = r_px * ss
            for a, b in zip(px, py):
                d.ellipse([a - rr, b - rr, a + rr, b + rr], fill=fill)
            im = im.resize((W, H), Image.LANCZOS)
            im.save(path)
        img = ImageMobject(str(path))
        img.set_resampling_algorithm(0)  # nearest at 1:1, keeps the AA from PIL
        img.height = H / PX_PER_UNIT
        img.move_to([(x0 + x1) / 2, (y0 + y1) / 2, 0])
        return img

    def avg_dots(self, bins, color=S.AVG, r=0.07, err=True, width=3.0):
        """bins: [[x, y, e], ...] -> VGroup(dots, bars)."""
        dots, bars = VGroup(), VGroup()
        for x, y, e in bins:
            if not (self.xr[0] <= x <= self.xr[1]):
                continue
            yc = float(np.clip(y, self.yr[0], self.yr[1]))
            if err:
                lo, hi = np.clip([y - e, y + e], self.yr[0], self.yr[1])
                bars.add(Line(self.c2p(x, lo), self.c2p(x, hi), color=color, stroke_width=width))
            dots.add(Dot(self.c2p(x, yc), radius=r, color=color))
        return VGroup(bars, dots)

    def curve(self, xs, ys, color=S.HI, width=4):
        from manim import VMobject
        m = VMobject(stroke_color=color, stroke_width=width)
        m.set_points_as_corners([self.c2p(a, b) for a, b in zip(xs, ys)])
        return m


def wipe_in(scene, img, plot: Plot, run_time=2.0, keep_front=()):
    """Reveal `img` left to right with a background-coloured mask; the plot frame stays on top."""
    x0, y0, x1, y1 = plot.box()
    pad = 0.2
    mask = Rectangle(width=x1 - x0 + 2 * pad, height=y1 - y0 + 2 * pad, fill_color=S.BG, fill_opacity=1,
                     stroke_width=0).move_to([(x0 + x1) / 2, (y0 + y1) / 2, 0])
    scene.add(img, mask)
    scene.bring_to_front(plot.axes, *keep_front)
    right = mask.get_right()
    w0 = mask.width

    def upd(m, a):
        w = max(1e-3, w0 * (1 - a))
        m.stretch_to_fit_width(w)
        m.move_to(right + LEFT * w / 2)
        m.set_y((y0 + y1) / 2)

    scene.play(UpdateFromAlphaFunc(mask, upd), run_time=run_time, rate_func=rate_functions.linear)
    scene.remove(mask)
    return img


def bracket_v(p_top, p_bot, color=S.HI, tick=0.12, width=3):
    """Vertical measuring bracket between two points (same x)."""
    a, b = np.array(p_top), np.array(p_bot)
    return VGroup(Line(a, b, color=color, stroke_width=width),
                  Line(a + LEFT * tick, a + RIGHT * tick, color=color, stroke_width=width),
                  Line(b + LEFT * tick, b + RIGHT * tick, color=color, stroke_width=width))


def bracket_h(p_left, p_right, color=S.HI, tick=0.12, width=3):
    a, b = np.array(p_left), np.array(p_right)
    return VGroup(Line(a, b, color=color, stroke_width=width),
                  Line(a + DOWN * tick, a + UP * tick, color=color, stroke_width=width),
                  Line(b + DOWN * tick, b + UP * tick, color=color, stroke_width=width))
