"""Beats 1-4: hook, what TESS records, what a transit is, reading the graphs (stacking).
Each class renders exactly its beat's length from audio/timeline.json; real data comes from data/*.json."""
from __future__ import annotations

import numpy as np
from manim import (DOWN, LEFT, ORIGIN, RIGHT, UP, Arrow, Circle, Create, DashedLine, DashedVMobject, FadeIn,
                   FadeOut, Indicate, LaggedStart, Line, Rectangle, Succession, ValueTracker, VGroup, VMobject,
                   always_redraw, linear, smooth)

from owviz import icons as I
from owviz import plot as P
from owviz import style as S
from owviz.timeline import Beat


def overlap_area(d, R, r):
    """Area of overlap of two circles (radii R, r) whose centres are d apart."""
    if d >= R + r:
        return 0.0
    if d <= abs(R - r):
        return np.pi * min(R, r) ** 2
    a = r * r * np.arccos((d * d + r * r - R * R) / (2 * d * r))
    b = R * R * np.arccos((d * d + R * R - r * r) / (2 * d * R))
    c = 0.5 * np.sqrt((-d + r + R) * (d + r - R) * (d - r + R) * (d + r + R))
    return a + b - c


# ---------------------------------------------------------------------------------------------------------- beat 1
class B1(Beat):
    beat = "b1"

    def construct(self):
        stars = I.starfield()
        comp = I.pc(1.15).move_to([-4.3, -0.55, 0])
        sat = I.tess(0.7).move_to([4.4, 1.0, 0])
        p_a, p_b = sat.get_left() + LEFT * 0.1, comp.get_right() + UP * 0.6 + RIGHT * 0.1
        link = DashedLine(p_a, p_b, color=S.AVG, stroke_width=4, dash_length=0.14)
        tag = S.text("free NASA data", S.T_SMALL, S.AVG, weight="BOLD").next_to(link.get_center(), DOWN, 0.25)
        self.play(FadeIn(stars), FadeIn(S.illus_chip()), run_time=0.6)
        self.at("b1a")
        q = S.lines("Can a bedroom PC", "find a planet?", size=S.T_TITLE, weight="BOLD", buff=0.1)
        for r in q:
            r.set_x(0)
        q.move_to([0, 2.55, 0])
        self.play(FadeIn(q, shift=0.2 * UP), FadeIn(comp, shift=0.2 * RIGHT), FadeIn(sat, shift=0.2 * LEFT),
                  run_time=1.0)
        self.play(Create(link), FadeIn(tag), run_time=1.2)
        dots = VGroup(*[S.planet(0.05).set_fill(S.AVG, 1).set_stroke(width=0) for _ in range(4)])

        def flow(m, dt, _t=[0.0]):
            _t[0] += dt
            for k, d in enumerate(m):
                a = ((_t[0] * 0.45) + k / len(m)) % 1.0
                d.move_to(p_a + (p_b - p_a) * a)
        dots.add_updater(flow)
        self.add(dots)
        self.at("b1b")
        tried = S.chip("We tried.", S.HI, S.T_H2).next_to(q, DOWN, 0.35)
        self.play(FadeIn(tried, scale=1.2), run_time=0.5)
        self.at("b1c")
        steps = VGroup(*[S.label_card(s, accent=c) for s, c in
                         (("how it works", S.STAR), ("reading the graphs", S.AVG), ("what we found", S.OURS))])
        steps.arrange(RIGHT, buff=0.35).move_to([0.9, -1.85, 0])
        self.play(LaggedStart(*[FadeIn(s, shift=0.2 * UP) for s in steps], lag_ratio=0.45),
                  run_time=self.until(self.t("b1c", "end"), 2.4))
        self.finish()


# ---------------------------------------------------------------------------------------------------------- beat 2
class B2(Beat):
    beat = "b2"

    def construct(self):
        d = self.data("flare_star")
        t, y = np.array(d["t"]), np.array(d["y"])
        # --- TESS stares at a patch of sky (illustration)
        chip = S.illus_chip()
        sat = I.tess(1.0).move_to([-4.2, 0.9, 0])
        name = S.lines("TESS", size=S.T_H2, weight="BOLD").next_to(sat, DOWN, 0.45)
        sub = S.text("NASA space telescope", S.T_BODY, S.MUTED).next_to(name, DOWN, 0.12)
        self.play(FadeIn(chip), FadeIn(sat, shift=0.2 * UP), run_time=0.6)
        self.play(FadeIn(name), FadeIn(sub), run_time=0.5)
        self.at("b2b")
        patch = Rectangle(width=4.2, height=3.4, stroke_color=S.HI, stroke_width=3, fill_opacity=0).move_to([3.6, 1.0, 0])
        inside = I.starfield(38, seed=11, x=(1.7, 5.5), y=(-0.5, 2.5), r=(0.02, 0.06))
        beam = VGroup(Line(sat.get_right() + UP * 0.1, patch.get_corner(UP + LEFT), color=S.HI, stroke_width=1.5,
                           stroke_opacity=0.5),
                      Line(sat.get_right() + DOWN * 0.1, patch.get_corner(DOWN + LEFT), color=S.HI, stroke_width=1.5,
                           stroke_opacity=0.5))
        days = ValueTracker(0)
        clock = always_redraw(lambda: S.num(f"day {int(days.get_value()):2d} of ~27", S.T_BODY, S.HI)
                              .next_to(patch, DOWN, 0.25))
        note = S.text("brightness of every star, every few minutes", S.T_SMALL, S.MUTED).next_to(
            patch, DOWN, 0.85)
        self.play(Create(beam), Create(patch), FadeIn(inside), FadeIn(clock), FadeIn(note), run_time=1.0)
        self.play(days.animate.set_value(27), run_time=self.until("b2c", 4.5), rate_func=linear)
        # --- the light curve
        self.at("b2c", -0.2)
        self.play(*[FadeOut(m) for m in (sat, name, sub, patch, inside, beam, clock, note, chip)], run_time=0.5)
        pl = P.Plot((0, 25, 5), (-3, 5, 1), width=11.6, height=3.95, x_label="time (days)",
                    y_label="brightness change (%)").move_to([0.35, 0.3, 0])
        ttl = S.title_tl("A light curve")
        self.play(FadeIn(pl.frame), FadeIn(ttl), run_time=0.8)
        self.at("b2d")
        self.play(Indicate(pl.xl, color=S.HI, scale_factor=1.25), Indicate(pl.xt, color=S.HI, scale_factor=1.1),
                  run_time=1.2)
        self.at("b2e")
        self.play(Indicate(pl.yl, color=S.HI, scale_factor=1.15), run_time=1.0)
        zero = Line(pl.c2p(0, 0), pl.c2p(25, 0), color=S.HI, stroke_width=4)
        lab0 = S.label_card("0 = normal brightness\nbelow 0 = dimmer", size=S.T_SMALL).move_to(pl.c2p(6.5, 3.3))
        self.play(Create(zero), FadeIn(lab0), run_time=self.until(self.t("b2e", "end"), 1.2))
        self.at("b2f")
        self.play(FadeOut(lab0), FadeOut(zero), run_time=0.3)
        pts = pl.scatter(t, y, color=S.DATA, r_px=2.3, alpha=0.8)
        dchip = S.data_chip(f"red dwarf TIC {d['tic']} · Jun–Jul 2022")
        self.add(dchip)
        P.wipe_in(self, pts, pl, run_time=self.until("b2g", 2.4, floor=1.2))
        # spots: running mean, drawn per segment (no line across the gap)
        self.at("b2g")
        k = 37   # 6-hour running median: follows the spots, ignores the flares
        g0, g1 = d["gap"]
        curves = VGroup()
        for m in (t <= g0, t >= g1):
            tt, yy = t[m], y[m]
            sm = np.array([np.median(yy[i:i + k]) for i in range(0, len(yy) - k + 1, 3)])
            curves.add(pl.curve(tt[k // 2: k // 2 + 3 * len(sm): 3][:len(sm)], sm, color=S.HI, width=5))
        spot_lab = S.label_card("slow wiggles: dark starspots\nturning into view", size=S.T_SMALL).move_to(pl.c2p(6.5, 3.4))
        self.play(Create(curves, run_time=1.6, rate_func=linear), FadeIn(spot_lab, run_time=0.6))
        self.at("b2h")
        self.play(FadeOut(curves), FadeOut(spot_lab), run_time=0.3)
        gap_box = Rectangle(width=pl.c2p(g1, 0)[0] - pl.c2p(g0, 0)[0], height=pl.box()[3] - pl.box()[1],
                            stroke_width=0, fill_color=S.HI, fill_opacity=0.12).move_to(
            [(pl.c2p(g0, 0)[0] + pl.c2p(g1, 0)[0]) / 2, (pl.box()[1] + pl.box()[3]) / 2, 0])
        gap_lab = S.label_card("gap: data sent home", size=S.T_SMALL).next_to(gap_box, UP, 0.0).shift(DOWN * 0.55)
        self.play(FadeIn(gap_box), FadeIn(gap_lab), run_time=0.6)
        self.at("b2i")
        self.play(FadeOut(gap_box), FadeOut(gap_lab), run_time=0.3)
        # flare points: well above the 6-hour running median
        med = np.array([np.median(y[max(0, i - 18):i + 19]) for i in range(len(y))])
        fm = (y - med) > 0.8
        fpts = pl.scatter(t[fm], y[fm], color=S.HI, r_px=4.2, alpha=1.0)
        rings = VGroup(*[Circle(radius=0.22, stroke_color=S.HI, stroke_width=4).move_to(
            pl.c2p(f["t"], min(f["y"], 5) - 0.12)) for f in d["flares"]])
        fl_lab = S.label_card("flares", size=S.T_SMALL).move_to(pl.c2p(16.5, 3.9))
        self.play(FadeIn(fpts), LaggedStart(*[Create(r) for r in rings], lag_ratio=0.25), FadeIn(fl_lab),
                  run_time=1.5)
        self.finish()


# ---------------------------------------------------------------------------------------------------------- beat 3
class B3(Beat):
    beat = "b3"

    def construct(self):
        d = self.data("lhs1140")
        chip = S.illus_chip()
        R, r0 = 1.45, 0.24
        sc = np.array([-3.7, 0.75, 0])
        star = S.red_dwarf(R).move_to(sc)
        px = ValueTracker(-3.0)                  # planet x relative to the star centre (units)
        pr = ValueTracker(r0)
        yoff = -0.35
        pl_dot = always_redraw(lambda: S.planet(pr.get_value()).move_to(sc + np.array([px.get_value(), yoff, 0])))
        # schematic light curve on the right
        ax0, ay0, W, H = 0.9, -0.55, 5.8, 2.6
        frame = VGroup(Line([ax0, ay0, 0], [ax0 + W, ay0, 0], color=S.MUTED, stroke_width=2),
                       Line([ax0, ay0, 0], [ax0, ay0 + H, 0], color=S.MUTED, stroke_width=2))
        xl = S.text("time", S.T_SMALL, S.INK).next_to(frame[0], DOWN, 0.15)
        yl = S.text("brightness", S.T_SMALL, S.INK).rotate(np.pi / 2).next_to(frame[1], LEFT, 0.15)
        top = ay0 + H * 0.82
        depth_scale = 1.6 / 0.12               # units of plot height per fractional dip (schematic)

        def flux():
            dd = np.hypot(px.get_value(), yoff)
            return 1 - overlap_area(dd, R, pr.get_value()) / (np.pi * R * R)

        def xpos():
            return ax0 + W * (px.get_value() + 3.0) / 6.0

        trace = VMobject(stroke_color=S.AVG, stroke_width=5)
        trace.set_points_as_corners([[xpos(), top, 0], [xpos() + 1e-3, top, 0]])

        def grow(m):
            p = np.array([xpos(), top - (1 - flux()) * depth_scale, 0])
            if np.linalg.norm(p - m.points[-1]) > 0.01:
                m.add_points_as_corners([p])
        trace.add_updater(grow)
        head = always_redraw(lambda: S.planet(0.07).set_fill(S.AVG, 1).set_stroke(width=0).move_to(
            [xpos(), top - (1 - flux()) * depth_scale, 0]))
        self.play(FadeIn(chip), FadeIn(star), FadeIn(frame), FadeIn(xl), FadeIn(yl), run_time=0.6)
        self.add(pl_dot, trace, head)
        self.at("b3a")
        self.play(px.animate.set_value(3.0), run_time=self.until(self.t("b3b", "end"), 7.5), rate_func=linear)
        trace.clear_updaters()
        self.at("b3c")
        dip_x = ax0 + W * 0.5
        dip_bottom = top - (1 - (1 - (r0 / R) ** 2)) * depth_scale
        br = P.bracket_v([dip_x + 1.7, top, 0], [dip_x + 1.7, dip_bottom, 0])
        tr_lab = S.label_card("a transit", size=S.T_BODY).next_to(br, RIGHT, 0.15)
        tr_lab.shift(LEFT * max(0, tr_lab.get_right()[0] - 6.9))
        self.play(Create(br), FadeIn(tr_lab), run_time=0.6)
        self.at("b3d")
        self.play(FadeOut(head), FadeOut(tr_lab), FadeOut(br), FadeOut(trace), run_time=0.3)
        px.set_value(0.0)
        rule = S.label_card("dip ≈ planet's area ÷ star's area", size=S.T_BODY).move_to([0, -2.1, 0])
        bar_bg = Rectangle(width=0.5, height=2.2, stroke_color=S.MUTED, stroke_width=2).move_to([4.6, 0.85, 0])
        bar = always_redraw(lambda: Rectangle(width=0.5, height=max(0.01, 2.2 * (pr.get_value() / R) ** 2 / 0.12),
                                              fill_color=S.AVG, fill_opacity=1, stroke_width=0)
                            .align_to(bar_bg, UP).set_x(4.6))
        bar_lab = S.text("dip depth", S.T_SMALL, S.INK).next_to(bar_bg, DOWN, 0.15)
        bigger = S.text("bigger planet → deeper dip", S.T_SMALL, S.MUTED).next_to(bar_bg, LEFT, 0.35).shift(DOWN * 0.6)
        self.play(FadeOut(frame), FadeOut(xl), FadeOut(yl), FadeIn(rule), FadeIn(bar_bg), FadeIn(bar),
                  FadeIn(bar_lab), run_time=0.6)
        self.play(pr.animate.set_value(0.5), FadeIn(bigger), run_time=self.until(self.t("b3d", "end"), 2.5))
        # --- the real one
        self.at("b3e", -0.15)
        self.remove(pl_dot)
        self.play(*[FadeOut(m) for m in (star, rule, bar_bg, bar, bar_lab, bigger, chip)], run_time=0.4)
        top_pl = P.Plot((0, 20, 5), (-1.0, 0.5, 0.5), width=11.4, height=1.75, x_label="time (days)",
                        y_label="%", y_fmt="{:g}").move_to([0.3, 1.95, 0])
        dchip = S.data_chip("LHS 1140 · Sep–Oct 2018")
        self.play(FadeIn(top_pl.frame), FadeIn(dchip), run_time=0.4)
        pts = top_pl.scatter(d["s3_t"], d["s3_y"], r_px=2.0, alpha=0.8)
        P.wipe_in(self, pts, top_pl, run_time=1.4)
        tc = d["transit_s3"]
        name = S.label_card("LHS 1140 b", size=S.T_SMALL, accent=S.AVG).move_to(top_pl.c2p(tc + 2.6, -0.62))
        self.play(FadeIn(name), run_time=0.4)
        # zoom
        self.at("b3f", -0.1)
        zx = 10 / 24
        zbox = Rectangle(width=top_pl.c2p(tc + zx, 0)[0] - top_pl.c2p(tc - zx, 0)[0],
                         height=top_pl.box()[3] - top_pl.box()[1], stroke_color=S.HI, stroke_width=2.5).move_to(
            [top_pl.c2p(tc, 0)[0], (top_pl.box()[1] + top_pl.box()[3]) / 2, 0])
        zp = P.Plot((-10, 10, 5), (-1.0, 0.5, 0.5), width=9.6, height=1.85, x_label="hours from the middle of the dip",
                    y_label="%").move_to([0.4, -0.9, 0])
        links = VGroup(DashedLine(zbox.get_corner(DOWN + LEFT), zp.c2p(-10, 0.5), color=S.HI, stroke_width=1.5),
                       DashedLine(zbox.get_corner(DOWN + RIGHT), zp.c2p(10, 0.5), color=S.HI, stroke_width=1.5))
        self.play(FadeOut(name), Create(zbox), FadeIn(zp.frame), Create(links), run_time=0.8)
        zpts = zp.scatter(d["zoom_x"], d["zoom_y"], r_px=4.0, alpha=0.9)
        self.play(FadeIn(zpts), run_time=0.6)
        depth = self.nums["lhs_depth_center_pct"]   # 0.639; said and shown as "about 0.6%"
        bdep = P.bracket_v(zp.c2p(2.6, 0), zp.c2p(2.6, -depth))
        ldep = S.text("≈ 0.6% dimmer", S.T_SMALL, S.HI, weight="BOLD").next_to(bdep, RIGHT, 0.15)
        bdur = P.bracket_h(zp.c2p(-d["dur_h"] / 2, 0.3), zp.c2p(d["dur_h"] / 2, 0.3))
        ldur = S.text("≈ 2 hours", S.T_SMALL, S.HI, weight="BOLD").next_to(bdur, LEFT, 0.2)
        self.play(Create(bdep), FadeIn(ldep), run_time=0.7)
        self.play(Create(bdur), FadeIn(ldur), run_time=0.7)
        self.at("b3g")
        per = self.nums["lhs_P_d"]
        arr = Arrow(top_pl.c2p(tc + 0.6, -0.78), top_pl.c2p(20.2, -0.78), color=S.AVG, stroke_width=5, buff=0,
                    max_tip_length_to_length_ratio=0.08)
        yr = S.label_card(f"one dip every {per:.1f} days: that's its year\n"
                          "(the next dip came after this visit ended)", size=S.T_BODY, accent=S.AVG).move_to(
            [0.4, -1.1, 0])
        self.play(*[FadeOut(m) for m in (zp.frame, zpts, bdep, ldep, bdur, ldur, links, zbox)], run_time=0.35)
        self.play(Create(arr), FadeIn(yr, shift=0.15 * UP), run_time=0.9)
        self.finish()


# ---------------------------------------------------------------------------------------------------------- beat 4
class B4(Beat):
    beat = "b4"

    def construct(self):
        d = self.data("toi700")
        trs = d["transits"]
        n_tr = len(trs)
        ttl = S.title_tl("Reading the graphs", "stacking")
        self.play(FadeIn(ttl), run_time=0.5)
        self.at("b4b")
        dchip = S.data_chip(f"TOI-700 · {self.nums['toi700d_first'][:4]}–{self.nums['toi700d_last'][:4]}")
        who = S.label_card("TOI-700 d: about Earth's size", size=S.T_BODY, accent=S.AVG).move_to([3.4, 2.45, 0])
        self.play(FadeIn(dchip), FadeIn(who), run_time=0.5)
        # one pass
        self.at("b4c", -0.2)
        one = max(range(n_tr), key=lambda i: len(trs[i]["x"]))
        pl = P.Plot((-10, 10, 5), (-0.3, 0.2, 0.1), width=11, height=3.8, x_label="hours from the expected dip",
                    y_label="brightness change (%)", y_fmt="{:.1f}").move_to([0.35, -0.2, 0])
        pts1 = pl.scatter(trs[one]["x"], trs[one]["y"], r_px=3.6, alpha=0.9)
        self.play(FadeIn(pl.frame), FadeIn(pts1), run_time=0.8)
        dep = self.nums["toi700d_depth_core_pct"]     # 0.053; said and shown as "about 0.05%"
        jit_v = self.nums["toi700d_point_scatter_pct"]  # 0.075; shown as "≈ 0.07%"
        box = DashedVMobject(VMobject().set_points_as_corners(
            [pl.c2p(-9.5, 0), pl.c2p(-1.5, 0), pl.c2p(-1.5, -dep), pl.c2p(1.5, -dep), pl.c2p(1.5, 0),
             pl.c2p(9.5, 0)]).set_stroke(S.HI, 5), num_dashes=60)
        blab = S.text(f"the dip we're after: {dep:.2f}%", S.T_SMALL, S.HI, weight="BOLD").move_to(pl.c2p(5.0, -0.25))
        jit = P.bracket_v(pl.c2p(-8.3, jit_v), pl.c2p(-8.3, -jit_v), color=S.DATA)
        jlab = S.text(f"jitter of each point ≈ {int(jit_v * 100) / 100:.2f}%", S.T_SMALL, S.DATA,
                      weight="BOLD").move_to(pl.c2p(-4.6, -0.25))
        self.play(Create(box), FadeIn(blab), run_time=1.0)
        self.play(Create(jit), FadeIn(jlab), run_time=0.7)
        self.at("b4d")
        inv = S.chip("invisible in one pass", S.BAD, S.T_BODY).move_to(pl.c2p(-3.0, 0.15))
        self.play(FadeIn(inv, scale=1.15), run_time=0.4)
        # cut a year of data into orbit-long pieces
        self.at("b4e", -0.2)
        self.play(*[FadeOut(m) for m in (pl.frame, pts1, box, blab, jit, jlab, inv, who)], run_time=0.4)
        yp = P.Plot((0, 360, 60), (-0.25, 0.2, 0.25), width=12.0, height=1.55, x_label="days (TOI-700, first year)",
                    y_label="", grid=False, tick_size=S.T_SMALL).move_to([0.2, 1.25, 0])
        yp.yt.set_opacity(0)
        ypts = yp.scatter(d["year_t"], d["year_y"], r_px=1.8, alpha=0.85)
        self.play(FadeIn(yp.frame), run_time=0.3)
        P.wipe_in(self, ypts, yp, run_time=1.1)
        P_ = d["P"]
        epochs = [e for e in d["year_epochs"] if 0 <= e - P_ / 2 and e + P_ / 2 <= 358]
        cuts = VGroup(*[DashedLine(yp.c2p(e - P_ / 2, -0.25), yp.c2p(e - P_ / 2, 0.2), color=S.HI, stroke_width=3)
                        for e in epochs] + [DashedLine(yp.c2p(epochs[-1] + P_ / 2, -0.25),
                                                       yp.c2p(epochs[-1] + P_ / 2, 0.2), color=S.HI, stroke_width=3)])
        marks = VGroup(*[S.planet(0.07).set_fill(S.AVG, 1).set_stroke(width=0).move_to(yp.c2p(e, 0.27))
                         for e in epochs])
        clab = S.text(f"cut every {P_:.1f} days, centred on each expected dip (orange)", S.T_SMALL, S.HI,
                      weight="BOLD").move_to([0.2, -0.45, 0])
        self.play(LaggedStart(*[Create(c) for c in cuts], lag_ratio=0.12), FadeIn(marks), FadeIn(clab),
                  run_time=self.until("b4f", 1.8, offset=-0.1))
        # line the pieces up
        self.at("b4f")
        x_all, y_all = np.array(d["year_t"]), np.array(d["year_y"])
        pieces = []
        for e in epochs:
            m = np.abs(x_all - e) <= P_ / 2
            pieces.append(yp.scatter(x_all[m], y_all[m], r_px=1.8, alpha=0.85))
        self.remove(ypts)
        self.add(*pieces)
        cx = yp.c2p(180, 0)[0]
        moves = []
        for k, (e, im) in enumerate(zip(epochs, pieces)):
            dx = cx - yp.c2p(e, 0)[0]
            moves.append(im.animate.shift(RIGHT * dx + DOWN * (2.1 + 0.12 * k)).set_opacity(0.35))
        self.play(FadeOut(cuts), FadeOut(marks), FadeOut(clab), FadeOut(yp.frame), run_time=0.3)
        self.play(LaggedStart(*moves, lag_ratio=0.12), run_time=1.6)
        guide = DashedLine([cx, 1.9, 0], [cx, -2.4, 0], color=S.HI, stroke_width=2)
        self.play(Create(guide), run_time=0.4)
        # the fold
        fp = P.Plot((-10, 10, 5), (-0.2, 0.15, 0.05), width=11, height=3.9, x_label="hours from the expected dip",
                    y_label="brightness change (%)", y_fmt="{:.2f}").move_to([0.35, -0.1, 0])
        layers = [fp.scatter(tr["x"], tr["y"], r_px=2.4, alpha=0.5) for tr in trs]
        n = ValueTracker(1)
        cum = d["cum"]
        avg = always_redraw(lambda: fp.avg_dots(cum[int(round(n.get_value())) - 1], r=0.065))
        cnt = always_redraw(lambda: S.num(f"transits stacked: {int(round(n.get_value()))}", S.T_BODY, S.AVG)
                            .move_to(fp.c2p(-5.2, 0.125)))
        self.play(*[FadeOut(p) for p in pieces], FadeOut(guide), FadeIn(fp.frame), FadeIn(layers[0]),
                  run_time=self.until("b4g", 0.9, offset=-0.3))
        self.add(cnt)
        self.at("b4g")
        lab = S.label_card("grey: every 10-minute measurement", size=S.T_SMALL, accent=S.DATA).move_to([2.6, 2.55, 0])
        self.play(FadeIn(lab), run_time=0.6)
        self.at("b4h")
        sx = -6.5
        band = Rectangle(width=fp.c2p(1 / 3, 0)[0] - fp.c2p(0, 0)[0], height=fp.box()[3] - fp.box()[1],
                         stroke_width=0, fill_color=S.HI, fill_opacity=0.18).move_to(
            [fp.c2p(sx, 0)[0], (fp.box()[1] + fp.box()[3]) / 2, 0])
        lab2 = S.label_card("orange: the average of each 20-minute slot", size=S.T_SMALL, accent=S.AVG).move_to(
            [2.2, 2.55, 0])
        self.add(avg)
        self.bring_to_front(cnt)
        self.play(FadeOut(lab), FadeIn(lab2), FadeIn(band), run_time=0.6)
        self.at("b4i")
        lab3 = S.label_card("bars: how unsure each average is", size=S.T_SMALL, accent=S.AVG).move_to([2.6, 2.55, 0])
        self.play(FadeOut(lab2), FadeIn(lab3), FadeOut(band), run_time=0.5)
        self.at("b4j", -0.1)
        for L in layers[1:]:
            L.set_opacity(0)
            self.add(L)
        self.bring_to_front(avg, cnt)

        def show_layers(_m):
            k = int(round(n.get_value()))
            for i, L in enumerate(layers[1:], start=1):
                L.set_opacity(1.0 if i < k else 0.0)
        ctl = VGroup()
        ctl.add_updater(show_layers)
        self.add(ctl)
        self.play(FadeOut(lab3), n.animate.set_value(n_tr), run_time=self.until(self.t("b4k", "start"), 4.0,
                                                                                 offset=0.6), rate_func=smooth)
        self.at("b4k")
        bd = P.bracket_h(fp.c2p(-1.5, -dep - 0.03), fp.c2p(1.5, -dep - 0.03))
        bl = S.text(f"≈ {dep:.2f}% dip, about {self.nums['toi700d_dur_h']:.0f} hours long", S.T_BODY, S.HI, weight="BOLD").move_to(fp.c2p(0, -0.135))
        bl_bg = Rectangle(width=bl.width + 0.25, height=bl.height + 0.16, fill_color=S.BG, fill_opacity=0.85,
                          stroke_width=0).move_to(bl)
        y0, y1 = self.nums["toi700d_first"][:4], self.nums["toi700d_last"][:4]
        there = S.label_card(f"{n_tr} transits, {y0}–{y1}, stacked: there it is", size=S.T_SMALL,
                             accent=S.GOOD).move_to([2.2, 2.55, 0])
        self.play(Create(bd), FadeIn(bl_bg), FadeIn(bl), FadeIn(there), run_time=0.8)
        self.finish()
