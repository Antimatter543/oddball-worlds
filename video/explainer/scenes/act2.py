"""Beats 5-8: why red dwarfs and the catch, how we avoid fooling ourselves, what we found, what else turned up.
Numbers come from data/facts.json (write-ups, with sources) and OUT/data/*.json (recomputed from light curves)."""
from __future__ import annotations

import datetime as dt
from pathlib import Path

import numpy as np
from manim import (DOWN, LEFT, RIGHT, UP, Annulus, ArcBetweenPoints, Circle, Create, DashedLine, FadeIn, FadeOut,
                   ImageMobject, LaggedStart, Line, Rectangle, Rotate, SurroundingRectangle, ValueTracker, VGroup,
                   always_redraw, linear)
from PIL import Image as PILImage

from owviz import icons as I
from owviz import plot as P
from owviz import style as S
from owviz.timeline import Beat

BTJD0 = dt.datetime(2014, 12, 8, 12)


def year_of(btjd: float) -> float:
    d = BTJD0 + dt.timedelta(days=btjd)
    y0 = dt.datetime(d.year, 1, 1)
    return d.year + (d - y0).total_seconds() / (365.25 * 86400)


def fmt_int(v: int) -> str:
    return f"{v:,}"


# ---------------------------------------------------------------------------------------------------------- beat 5
class B5(Beat):
    beat = "b5"

    def construct(self):
        F = self.facts
        lhs = self.data("lhs1140")
        ttl = S.title_tl("Why red dwarfs?")
        chip = S.illus_chip("ILLUSTRATION · NOT TO SCALE")
        self.play(FadeIn(ttl), FadeIn(chip), run_time=0.5)
        # same planet, two stars
        self.at("b5b", -0.1)
        sun = S.sun_star(1.55).move_to([-4.1, 0.3, 0])
        rd = S.red_dwarf(0.31).move_to([1.2, 0.3, 0])
        ls = S.text("Sun-like star", S.T_BODY, S.SUN, weight="BOLD").next_to(sun, DOWN, 0.3)
        lr = S.text("red dwarf", S.T_BODY, S.STAR, weight="BOLD").next_to(rd, DOWN, 0.95)
        p1 = S.planet(0.1).move_to(sun.get_center() + RIGHT * 0.25 + DOWN * 0.2)
        p2 = S.planet(0.1).move_to(rd.get_center() + RIGHT * 0.05 + DOWN * 0.05)
        self.play(FadeIn(sun), FadeIn(rd), FadeIn(ls), FadeIn(lr), run_time=0.6)
        self.play(FadeIn(p1, scale=0.5), FadeIn(p2, scale=0.5), run_time=0.5)
        # dip bars: (planet/star)^2 with the red dwarf 1/5 of the Sun's width -> 25x deeper (illustrative)
        base_y = 1.6
        b_sun = Rectangle(width=0.5, height=0.06, fill_color=S.SUN, fill_opacity=1, stroke_width=0).move_to(
            [4.4, base_y, 0], aligned_edge=UP)
        b_rd = Rectangle(width=0.5, height=1.5, fill_color=S.STAR, fill_opacity=1, stroke_width=0).move_to(
            [5.4, base_y, 0], aligned_edge=UP)
        bl = S.text("dip depth", S.T_SMALL, S.INK).move_to([4.9, base_y + 0.35, 0])
        bx = S.text("~25× deeper", S.T_BODY, S.STAR, weight="BOLD").next_to(b_rd, DOWN, 0.2).set_x(4.9)
        bn = S.text("(star 1/5 the Sun's width)", S.T_SMALL, S.MUTED).next_to(bx, DOWN, 0.1).set_x(4.9)
        self.play(FadeIn(bl), FadeIn(b_sun), FadeIn(b_rd, shift=0.2 * DOWN), FadeIn(bx), FadeIn(bn),
                  run_time=self.until(self.t("b5b", "end"), 1.2))
        # dim -> close, short year
        self.at("b5c", -0.1)
        self.play(*[FadeOut(m) for m in (b_sun, b_rd, bl, bx, bn, p1, p2, ls, lr)], run_time=0.3)
        hz_rd = Annulus(inner_radius=0.75, outer_radius=1.15, fill_color=S.GOOD, fill_opacity=0.22,
                        stroke_width=0).move_to(rd)
        orb_e = Circle(radius=2.6, stroke_color=S.MUTED, stroke_width=2).move_to(sun)
        e = S.planet(0.09).move_to(sun.get_center() + RIGHT * 2.6)
        pl = S.planet(0.08).move_to(rd.get_center() + RIGHT * 0.95)
        t_e = S.label_card("Earth: 365-day year", size=S.T_SMALL, accent=S.SUN).move_to([-4.1, -2.15, 0])
        lo, hi = F["temperate_year_days"]["value"]
        t_r = S.label_card(f"comfortable temperature:\n{lo}–{hi}-day year", size=S.T_SMALL, accent=S.GOOD).move_to(
            [4.4, 0.3, 0])
        self.play(Create(orb_e), FadeIn(e), FadeIn(hz_rd), FadeIn(pl), FadeIn(t_e), FadeIn(t_r), run_time=0.8)
        self.play(Rotate(pl, angle=2 * np.pi, about_point=rd.get_center()),
                  Rotate(e, angle=2 * np.pi * 0.09, about_point=sun.get_center()),
                  run_time=self.until(self.t("b5c", "end"), 3.0), rate_func=linear)
        # the catch: TESS visits of LHS 1140 (real dates)
        self.at("b5d", -0.15)
        self.play(*[FadeOut(m) for m in (sun, rd, hz_rd, orb_e, e, pl, t_e, t_r, chip)], run_time=0.35)
        x0, x1, ya = -6.0, 6.2, 0.95
        y_lo, y_hi = 2018, 2027

        def X(yr):
            return x0 + (x1 - x0) * (yr - y_lo) / (y_hi - y_lo)
        axis = Line([x0, ya, 0], [x1, ya, 0], color=S.MUTED, stroke_width=2)
        ticks = VGroup(*[VGroup(Line([X(y), ya - 0.07, 0], [X(y), ya + 0.07, 0], color=S.MUTED, stroke_width=2),
                                S.num(str(y), S.T_SMALL, S.MUTED).move_to([X(y + 0.5), ya - 0.3, 0]))
                         for y in range(y_lo, y_hi)])
        head = S.text("When TESS was watching LHS 1140", S.T_BODY, S.INK, weight="BOLD").move_to([0.8, 2.7, 0])
        dchip = S.data_chip("LHS 1140 · visit dates")
        blocks = VGroup()
        for v in lhs["visits"]:
            a, b = X(year_of(v["t_start"])), X(year_of(v["t_end"]))
            blocks.add(Rectangle(width=max(0.09, b - a), height=0.62, fill_color=S.INK, fill_opacity=0.85,
                                 stroke_width=0).move_to([(a + b) / 2, ya + 0.45, 0]))
        days = F["tess_visit_days"]["value"]
        vlab = S.text(f"each white bar = one visit, about {days} days", S.T_SMALL, S.INK).move_to([0, ya - 0.8, 0])
        self.play(FadeIn(head), FadeIn(dchip), Create(axis), FadeIn(ticks), run_time=0.6)
        self.play(LaggedStart(*[FadeIn(b, shift=0.2 * DOWN) for b in blocks], lag_ratio=0.35), FadeIn(vlab),
                  run_time=self.until(self.t("b5d", "end"), 2.0))
        self.at("b5e")
        dips = VGroup(*[S.planet(0.11).set_fill(S.AVG, 1).set_stroke(width=0).move_to([X(year_of(ep)), ya + 1.0, 0])
                        for ep in lhs["epochs"]])
        dl = S.text("one dip per visit", S.T_SMALL, S.AVG, weight="BOLD").next_to(dips[1], RIGHT, 0.3)
        self.play(LaggedStart(*[FadeIn(dp, scale=1.6) for dp in dips], lag_ratio=0.3), FadeIn(dl), run_time=1.0)
        self.at("b5f")
        nmax = F["published_max_visits"]["value"]
        th = P.bracket_h([blocks[0].get_left()[0] - 0.15, ya - 0.75, 0], [blocks[0].get_right()[0] + 0.15, ya - 0.75, 0],
                         color=S.THEIRS)
        tl = S.label_card(f"published search: at most {nmax} back-to-back visits\n→ 1 dip, so no way to tell its year",
                          size=S.T_SMALL, accent=S.THEIRS).move_to([-1.0, -0.55, 0])
        self.play(FadeOut(vlab), Create(th), FadeIn(tl), run_time=0.7)
        self.at("b5g")
        arcs = VGroup(*[ArcBetweenPoints(dips[i].get_center() + UP * 0.12, dips[i + 1].get_center() + UP * 0.12,
                                         angle=-0.45, color=S.OURS, stroke_width=5) for i in range(len(dips) - 1)])
        ol = S.label_card("ours: every visit, however far apart\n→ 3 dips, so the year is pinned down", size=S.T_SMALL,
                          accent=S.OURS).move_to([-1.0, -0.55, 0])
        self.play(FadeOut(dl), FadeOut(tl), FadeOut(th), FadeOut(head), Create(arcs), FadeIn(ol), run_time=0.9)
        self.at("b5h")
        self.play(FadeOut(ol), *[dp.animate.scale(1.5) for dp in dips], run_time=0.4)
        fp = P.Plot((-8, 8, 4), (-0.9, 0.3, 0.3), width=5.6, height=1.55, x_label="hours from the dip", y_label="%",
                    y_fmt="{:.1f}").move_to([-2.4, -1.35, 0])
        pts = fp.scatter(lhs["fold_x"], lhs["fold_y"], r_px=2.6, alpha=0.6)
        av = fp.avg_dots(lhs["fold_bins"], r=0.05, width=2)
        fl = S.label_card("3 dips stacked:\nLHS 1140 b, found on its own", size=S.T_SMALL, accent=S.GOOD).move_to(
            [3.6, -1.15, 0])
        self.play(FadeIn(fp.frame), FadeIn(pts), FadeIn(av), FadeIn(fl), run_time=0.9)
        self.at("b5i")
        miss = S.chip("the published search missed it", S.THEIRS, S.T_SMALL).next_to(fl, DOWN, 0.25)
        self.play(FadeIn(miss, shift=0.1 * UP), run_time=0.5)
        self.finish()


# ---------------------------------------------------------------------------------------------------------- beat 6
class B6(Beat):
    beat = "b6"

    def construct(self):
        F = self.facts
        lhs = self.data("lhs1140")
        ttl = S.title_tl("How we avoid fooling ourselves")
        self.play(FadeIn(ttl), run_time=0.6)
        # 1. fake planets in real data
        self.at("b6b", -0.1)
        t, y = np.array(lhs["s3_t"]), np.array(lhs["s3_y"])
        m = (t > 1.0) & (t < 7.0)
        t, y = t[m] - 1.0, y[m]
        pl = P.Plot((0, 6, 1), (-0.9, 0.4, 0.3), width=10.5, height=1.9, x_label="days (real LHS 1140 data)",
                    y_label="%", y_fmt="{:.1f}").move_to([0.4, 1.3, 0])
        inj = (np.abs(t - 3.0) < 2.0 / 24)
        base = pl.scatter(t[~inj], y[~inj], r_px=2.6, alpha=0.8)
        moving = pl.scatter(t[inj], y[inj], r_px=2.6, alpha=0.95, color=S.DATA)
        fake_depth = 0.45
        sunk = pl.scatter(t[inj], y[inj] - fake_depth, r_px=3.6, alpha=1.0, color=S.FAKE)
        tag = S.chip("REAL DATA + A FAKE DIP WE ADDED", S.FAKE).move_to([3.9, 2.5, 0])
        self.play(FadeIn(pl.frame), FadeIn(base), FadeIn(moving), FadeIn(tag), run_time=0.7)
        flab = S.text("fake planet", S.T_SMALL, S.FAKE, weight="BOLD").move_to(pl.c2p(3.0, -0.78)).shift(RIGHT * 1.3)
        self.play(FadeOut(moving), FadeIn(sunk, shift=DOWN * 0.3), FadeIn(flab), run_time=1.0)
        self.at("b6c", -0.1)
        p6 = F["inj_recovery_6plus_pct"]
        t1 = S.stat_tile(f"{p6['value']}%", "of small fakes caught\n(1–1.5× Earth's width, 15–30-day years,\n"
                                            "stars TESS watched 6+ times)", color=S.OURS, width=5.6).move_to([-2.9, -1.45, 0])
        self.play(FadeIn(t1, shift=0.2 * UP), run_time=0.6)
        self.at("b6d")
        a, b = F["inj_recovery_survey_pct"]["value"]
        t2 = S.stat_tile("~1 in 5", f"across the whole survey ({a}–{b}%):\nmost stars got fewer visits",
                         color=S.OURS, width=5.6).move_to([3.1, -1.45, 0])
        t2[1][1].set_x(t2[0].get_x())
        self.play(FadeIn(t2, shift=0.2 * UP), run_time=0.6)
        # 2. scrambled copies
        self.at("b6e", -0.15)
        self.play(*[FadeOut(mm) for mm in (pl.frame, base, sunk, flab, tag, t1, t2)], run_time=0.35)
        toi = self.data("toi700")
        yt, yy = np.array(toi["year_t"]), np.array(toi["year_y"])
        sp = P.Plot((0, 360, 60), (-0.25, 0.2, 0.25), width=12, height=1.3, grid=False).move_to([0.2, 1.4, 0])
        n = 8
        edges = np.linspace(0, 358, n + 1)
        segs = [sp.scatter(yt[(yt >= edges[k]) & (yt < edges[k + 1])], yy[(yt >= edges[k]) & (yt < edges[k + 1])],
                          r_px=1.8, alpha=0.85) for k in range(n)]
        dchip = S.chip("REAL DATA, SCRAMBLED BY US", S.FAKE).move_to([3.9, 2.5, 0])
        self.play(*[FadeIn(s) for s in segs], FadeIn(dchip), run_time=0.5)
        order = [5, 2, 7, 0, 3, 6, 1, 4]
        w = sp.c2p(edges[1], 0)[0] - sp.c2p(edges[0], 0)[0]
        anims = []
        for k, s in enumerate(segs):
            new_slot = order.index(k)
            anims.append(s.animate.shift(RIGHT * (new_slot - k) * w))
        self.play(*anims, run_time=1.2)
        for s in segs:
            s.generate_target()
        self.play(*[s.animate.set_color(S.FAKE) for s in segs], run_time=0.4)
        sl = S.text("scrambled copy: no real dip can line up", S.T_SMALL, S.FAKE, weight="BOLD").next_to(
            sp, DOWN, 0.25)
        self.play(FadeIn(sl), run_time=0.4)
        self.at("b6f")
        nt = S.label_card("search it the same way → how many false alarms\nplain noise leaves behind",
                          size=S.T_BODY, accent=S.FAKE).move_to([0, -1.1, 0])
        self.play(FadeIn(nt, shift=0.2 * UP), run_time=0.6)
        # 3. rules written first
        self.at("b6g", -0.15)
        self.play(*[FadeOut(mm) for mm in (*segs, sl, nt, dchip)], run_time=0.35)
        lk = I.lock(1.0).move_to([-3.4, 0.7, 0])
        rules = S.label_card(f"rules written down first\n(fixed {F['preregistered_date']['value']}, before any search)",
                             size=S.T_BODY, accent=S.HI).next_to(lk, RIGHT, 0.4)
        self.play(FadeIn(lk, scale=1.3), FadeIn(rules), run_time=0.7)
        # 4. checks on each signal
        self.at("b6h", -0.1)
        self.play(VGroup(lk, rules).animate.scale(0.75).move_to([0, 2.45, 0]), run_time=0.5)
        chip = S.illus_chip()
        grid = I.pixel_grid(6, 0.42).move_to([-3.3, -0.55, 0])
        tgt = S.red_dwarf(0.12).move_to(grid.get_center() + LEFT * 0.21 + DOWN * 0.21)
        nb = S.red_dwarf(0.07).move_to(grid.get_center() + RIGHT * 0.63 + UP * 0.55)
        q1 = S.label_card("is the dip on our star,\nor on a neighbour?", size=S.T_SMALL).next_to(grid, RIGHT, 0.35)
        self.play(FadeIn(chip), FadeIn(grid), FadeIn(tgt), FadeIn(nb), FadeIn(q1), run_time=0.7)
        ring = Circle(radius=0.2, stroke_color=S.HI, stroke_width=4).move_to(tgt)
        self.play(Create(ring), run_time=0.4)
        self.play(ring.animate.move_to(nb), run_time=0.6)
        self.play(ring.animate.move_to(tgt), run_time=0.6)
        self.at("b6i")
        pair = I.binary(0.26, 0.18, 0.8).move_to([4.4, -0.7, 0])
        q2 = S.label_card("is the star secretly a pair?", size=S.T_SMALL).next_to(pair, DOWN, 0.35)
        self.play(FadeIn(pair), FadeIn(q2), run_time=0.5)
        center = pair[0].get_center()
        self.play(Rotate(VGroup(pair[1], pair[2]), angle=2 * np.pi, about_point=center),
                  run_time=self.until(self.dur - 0.5, 2.5), rate_func=linear)
        self.finish()


# ---------------------------------------------------------------------------------------------------------- beat 7
class B7(Beat):
    beat = "b7"

    def construct(self):
        F = self.facts
        ttl = S.title_tl("What we found")
        self.play(FadeIn(ttl), run_time=0.5)
        # how many stars
        self.at("b7b", -0.1)
        chip = S.illus_chip("ILLUSTRATION · STAR POSITIONS")
        c = np.array([-3.9, -0.2, 0])
        r1, r2 = 1.15, 2.3
        rng = np.random.default_rng(7)
        dots = VGroup()
        for k in range(320):
            rr = r2 * np.sqrt(rng.uniform(0, 1))
            a = rng.uniform(0, 2 * np.pi)
            dots.add(S.planet(0.025).set_fill(S.STAR, 0.9).set_stroke(width=0).move_to(c + rr * np.array(
                [np.cos(a), np.sin(a), 0])))
        ring1 = Circle(radius=r1, stroke_color=S.OURS, stroke_width=3).move_to(c)
        ring2 = Circle(radius=r2, stroke_color=S.OURS, stroke_width=3, stroke_opacity=0.6).move_to(c)
        sun = S.sun_star(0.08).move_to(c)
        you = S.text("us", S.T_SMALL, S.SUN).next_to(sun, DOWN, 0.08)
        l1 = S.text(f"inner ring: 50 parsecs ≈ {F['pc50_in_lightyears_approx']['value']} light years", S.T_SMALL,
                    S.OURS, weight="BOLD").next_to(ring2, DOWN, 0.12)
        l1_bg = Rectangle(width=l1.width + 0.15, height=l1.height + 0.1, fill_color=S.BG, fill_opacity=0.85,
                          stroke_width=0).move_to(l1)
        l2 = S.text("100 parsecs", S.T_SMALL, S.OURS, weight="BOLD").next_to(ring2, UP, 0.08)
        n50, n100 = F["survey50_searched"]["value"], F["survey100_searched"]["value"]
        t1 = S.stat_tile(fmt_int(n50), "red dwarfs within 50 parsecs", width=4.6).move_to([3.2, 1.55, 0])
        t2 = S.stat_tile(fmt_int(n100), "red dwarfs at 50–100 parsecs", width=4.6).move_to([3.2, -0.6, 0])
        self.play(FadeIn(chip), FadeIn(sun), FadeIn(you), Create(ring1), FadeIn(l1_bg), FadeIn(l1), FadeIn(t1),
                  FadeIn(VGroup(*[d for d in dots if np.linalg.norm(d.get_center() - c) < r1])), run_time=1.2)
        self.play(Create(ring2), FadeIn(l2), FadeIn(t2),
                  FadeIn(VGroup(*[d for d in dots if np.linalg.norm(d.get_center() - c) >= r1])), run_time=1.2)
        tot = S.text(f"≈ {fmt_int(F['total_searched_approx']['value'])} stars searched", S.T_BODY, S.INK,
                     weight="BOLD").next_to(t2, DOWN, 0.3)
        self.play(FadeIn(tot), run_time=0.5)
        # known planets, new planets
        self.at("b7c", -0.15)
        self.play(*[FadeOut(mm) for mm in (dots, ring1, ring2, sun, you, l1, l1_bg, l2, t1, t2, tot, chip)],
                  run_time=0.35)
        k50, k100 = F["known_refound_50"]["value"], F["known_refound_100"]["value"]
        g1 = S.stat_tile("all", f"known planets and candidates in range\nfound again, blind ({k50} + {k100})", color=S.GOOD,
                         width=5.4).move_to([-3.0, 0.5, 0])
        for r_ in g1[1][1]:
            r_.set_x(g1[0].get_x())
        self.play(FadeIn(g1, shift=0.2 * UP), run_time=0.6)
        self.at("b7d")
        g2 = S.stat_tile("0", "new planets", color=S.INK, width=5.4).move_to([3.0, 0.5, 0])
        self.play(FadeIn(g2, shift=0.2 * UP), run_time=0.6)
        # leftovers vs noise
        self.at("b7e", -0.15)
        self.play(FadeOut(g1), FadeOut(g2), run_time=0.35)
        ch = P.Plot((0, 2, 1), (0, 90, 30), width=8.0, height=3.9, y_label="signals left after all checks",
                    grid=True).move_to([-1.9, -0.15, 0])
        ch.xt.set_opacity(0)
        groups = [("within 50 pc", F["survivors_50"]["value"], F["expected_noise_50"]),
                  ("50–100 pc", F["survivors_100"]["value"], F["expected_noise_100"])]
        bars, labels, whisk, vals = VGroup(), VGroup(), VGroup(), VGroup()
        bw = 0.75
        for k, (name, got, exp) in enumerate(groups):
            xc = 0.5 + k
            for j, (v, col) in enumerate(((got, S.AVG), (exp["value"], S.FAKE))):
                xx = ch.c2p(xc, 0)[0] + (j - 0.5) * (bw + 0.1)
                h = ch.c2p(0, v)[1] - ch.c2p(0, 0)[1]
                bars.add(Rectangle(width=bw, height=h, fill_color=col, fill_opacity=1, stroke_width=0).move_to(
                    [xx, ch.c2p(0, 0)[1] + h / 2, 0]))
                vals.add(S.num(("~" if j else "") + str(v), S.T_BODY, col).move_to([xx - 0.62 * (1 - 2 * j) * 0 + 0,
                                                                                    ch.c2p(0, v)[1] + 0.25, 0]))
                if j == 1:
                    lo, hi = exp["range"]
                    whisk.add(P.bracket_v([xx, ch.c2p(0, hi)[1], 0], [xx, ch.c2p(0, lo)[1], 0], color=S.INK,
                                          width=2.5).set_opacity(0.85))
            labels.add(S.text(name, S.T_SMALL, S.INK, weight="BOLD").move_to([ch.c2p(xc, 0)[0], ch.c2p(0, 0)[1] - 0.3, 0]))
        # value labels sit beside the noise whisker, not on it
        for k in range(2):
            vals[2 * k + 1].shift(RIGHT * 0.62)
        leg = VGroup(S.label_card("left after checks", size=S.T_SMALL, accent=S.AVG),
                     S.label_card("expected from noise alone\n(bar: 95% range)", size=S.T_SMALL, accent=S.FAKE)
                     ).arrange(DOWN, buff=0.25, aligned_edge=LEFT).move_to([4.35, 0.3, 0])
        self.play(FadeIn(ch.frame), FadeIn(labels), FadeIn(leg), run_time=0.5)
        self.play(LaggedStart(*[FadeIn(b, shift=0.3 * UP) for b in bars[0:2]], lag_ratio=0.5),
                  FadeIn(vals[0:2]), FadeIn(whisk[0]), run_time=1.2)
        self.play(LaggedStart(*[FadeIn(b, shift=0.3 * UP) for b in bars[2:4]], lag_ratio=0.5),
                  FadeIn(vals[2:4]), FadeIn(whisk[1]), run_time=1.2)
        verdict = S.chip("as many as noise alone would leave", S.HI, S.T_SMALL).move_to([-1.9, 2.45, 0])
        self.play(FadeIn(verdict), run_time=0.4)
        # the best-looking one was a binary
        self.at("b7f", -0.15)
        self.play(*[FadeOut(mm) for mm in (ch.frame, bars, vals, whisk, labels, leg, verdict)], run_time=0.35)
        bf = F["best50"]
        pair = I.binary(0.34, 0.24, 1.0).move_to([-4.2, 0.45, 0])
        card = S.label_card(f"best-looking signal: TIC {bf['tic']}\n{bf['depth_pct']}% dip, seen {bf['n_dips']} times, "
                            f"{bf['period_d']} days apart\nits speed towards us changes by {bf['rv_change_kms']} km/s "
                            f"in {bf['rv_nights']} nights", size=S.T_SMALL, accent=S.BAD).move_to([1.7, 0.75, 0])
        verdict2 = S.chip("TWO STARS ORBITING EACH OTHER", S.BAD, S.T_BODY).next_to(card, DOWN, 0.3)
        self.play(FadeIn(pair), FadeIn(card), run_time=0.6)
        self.play(FadeIn(verdict2, scale=1.15),
                  Rotate(VGroup(pair[1], pair[2]), angle=np.pi, about_point=pair[0].get_center()), run_time=1.2)
        # two open signals
        self.at("b7g", -0.15)
        self.play(*[FadeOut(mm) for mm in (pair, card, verdict2)], run_time=0.35)
        o1, o2 = F["open1"], F["open2"]
        head = S.chip("STILL OPEN · NEITHER IS A PLANET CANDIDATE", S.HI, S.T_SMALL).move_to([0, 2.55, 0])
        c1 = S.label_card(f"TIC {o1['tic']}\n{o1['depth_pct']}% dip every {o1['period_d']} days\n"
                          f"{o1['n_transits']} transits; more likely noise\nTESS looks again {o1['tess_again']}",
                          size=23, accent=S.OURS).move_to([-3.55, 0.2, 0])
        c2 = S.label_card(f"TIC {o2['tic']}\n{o2['depth_pct']}% dip, only {o2['dur_h']} hour long\n"
                          f"every {o2['period_d']} days, seen {o2['n_dips']}× in {o2['year']}\n"
                          f"too short: probably an eclipsing star\nTESS is watching it now",
                          size=23, accent=S.OURS).move_to([3.55, 0.2, 0])
        self.play(FadeIn(head), run_time=0.4)
        self.at("b7h")
        self.play(FadeIn(c1, shift=0.2 * RIGHT), run_time=0.6)
        self.at("b7i")
        self.play(FadeIn(c2, shift=0.2 * LEFT), run_time=0.6)
        self.finish()


# ---------------------------------------------------------------------------------------------------------- beat 8
class B8(Beat):
    beat = "b8"

    def construct(self):
        F = self.facts
        ttl = S.title_tl("A measured “nothing”")
        self.play(FadeIn(ttl), run_time=0.5)
        rows = F["recovery_by_visits_pct"]["value"]
        sub = S.text("chance we'd have caught a small planet, by how often TESS watched the star", S.T_SMALL,
                     S.MUTED).move_to([0, 2.45, 0])
        bars = VGroup()
        for k, (name, pct) in enumerate(rows):
            yy = 1.5 - 0.95 * k
            lab = S.text(name, S.T_BODY, S.INK).move_to([-4.6, yy, 0], aligned_edge=RIGHT).shift(RIGHT * 1.1)
            bg = Rectangle(width=8.0, height=0.55, stroke_color=S.FAINT, stroke_width=2).move_to([1.6, yy, 0])
            b = Rectangle(width=max(0.05, 8.0 * pct / 100), height=0.55, fill_color=S.OURS, fill_opacity=1,
                          stroke_width=0).align_to(bg, LEFT).set_y(yy)
            v = S.num(f"{pct}%", S.T_BODY, S.OURS).next_to(b, RIGHT, 0.2)
            bars.add(VGroup(lab, bg, b, v))
        self.play(FadeIn(sub), LaggedStart(*[FadeIn(b, shift=0.2 * RIGHT) for b in bars], lag_ratio=0.3),
                  run_time=self.until("b8f", 2.4, offset=-0.2))
        # what else turned up in the rejects (docs/cool_objects_v1.md)
        self.at("b8f", -0.15)
        ttl2 = S.title_tl("What else turned up")
        self.play(*[FadeOut(m) for m in (bars, sub)], FadeOut(ttl), FadeIn(ttl2), run_time=0.4)
        sp = F["cool_unreported_split"]["value"]
        t1 = S.stat_tile(f"~{F['cool_real_objects']['value']}", "real things that aren't planets",
                         width=4.6).move_to([-2.6, 0.85, 0])
        t2 = S.stat_tile(str(F["cool_unreported"]["value"]), "look unreported in\nthe catalogues we checked",
                         color=S.HI, width=4.6).move_to([2.6, 0.85, 0])
        split = S.lines(f"among the {fmt_int(F['cool_flagged_stars']['value'])} stars our search flagged "
                        f"and then rejected as planets",
                        f"the {F['cool_unreported']['value']}: {sp['eb_pairs'] + sp['partly']} eclipsing pairs of "
                        f"stars ({sp['partly']} already listed, but not as eclipsing),",
                        f"{sp['young_dippers']} young stars with dips that come and go, "
                        f"{sp['three_dimmings']} star dimmed three times, {sp['single_dip']} single deep dip",
                        size=S.T_SMALL, color=S.MUTED)
        for r in split:
            r.set_x(0)
        split.move_to([0, -1.35, 0])
        self.play(FadeIn(t1, shift=0.15 * UP), run_time=0.6)
        self.play(FadeIn(t2, shift=0.15 * UP), FadeIn(split), run_time=0.7)
        # one of them: the wobble and two eclipses (real TESS data; plot panels from the cool-objects note)
        self.at("b8g", -0.15)
        cw = F["cool_wobble"]
        self.play(*[FadeOut(m) for m in (t1, t2, split)], run_time=0.35)
        src = Path.home() / "Projects/oddball-worlds/outputs/planets_spike/visuals/cool_01_wobble_and_eclipses.png"
        crop = P.WORK / "cool01_panels.png"
        crop.parent.mkdir(parents=True, exist_ok=True)
        with PILImage.open(src) as im:          # keep the two plot panels; our own labels go on top
            im.crop((40, 195, im.width, im.height)).save(crop)
        img = ImageMobject(str(crop)).set_height(4.3).move_to([-2.35, -0.45, 0])
        frame = SurroundingRectangle(img, buff=0.04, color=S.PANEL_EDGE, stroke_width=2, corner_radius=0.08)
        L, R, T, B = img.get_left()[0], img.get_right()[0], img.get_top()[1], img.get_bottom()[1]

        def at(fx, fy):   # fractions of the cropped image -> scene point
            return [L + (R - L) * fx, T - (T - B) * fy, 0]
        hdr = VGroup(S.text(cw["eclipses"][0], S.T_BODY, S.INK, weight="BOLD").move_to(at(0.29, 0)).shift(UP * 0.3),
                     S.text(cw["eclipses"][1], S.T_BODY, S.INK, weight="BOLD").move_to(at(0.76, 0)).shift(UP * 0.3))
        deps = VGroup(S.text(f"−{cw['depths_pct'][0]}%", S.T_SMALL, S.HI, weight="BOLD").move_to(at(0.39, 0.52)),
                      S.text(f"−{cw['depths_pct'][1]}%", S.T_SMALL, S.HI, weight="BOLD").move_to(at(0.86, 0.69)))
        chip = S.data_chip(f"TIC {cw['tic']}")
        c1 = S.label_card(f"Gaia: it wobbles around\na hidden partner\nevery {cw['gaia_period_d']} days",
                          size=S.T_SMALL, accent=S.THEIRS).move_to([4.75, 0.75, 0])
        c2 = S.label_card("TESS: two eclipses,\njust when that orbit\nsays the stars line up",
                          size=S.T_SMALL, accent=S.AVG).move_to([4.75, -0.95, 0])
        far = S.text(f"two stars, {cw['ly']} light years away", S.T_SMALL, S.MUTED).move_to([4.6, -2.25, 0])
        self.play(FadeIn(chip), FadeIn(img), Create(frame), FadeIn(hdr), run_time=0.7)
        self.play(FadeIn(c1, shift=0.15 * LEFT), run_time=0.5)
        self.play(FadeIn(c2, shift=0.15 * LEFT), FadeIn(deps), FadeIn(far), run_time=0.5)
        self.at("b8e", -0.1)
        self.play(*[FadeOut(m) for m in (img, frame, chip, hdr, deps, c1, c2, far, ttl2)], run_time=0.35)
        end = S.lines("oddball-worlds", size=S.T_TITLE, weight="BOLD")
        sub2 = S.text("a planet search with free NASA TESS data · November 2026", S.T_BODY, S.MUTED)
        g = VGroup(end, sub2).arrange(DOWN, buff=0.3).move_to([0, 0.9, 0])
        xs = np.linspace(-3, 3, 200)
        ys = -0.35 * (np.abs(xs) < 0.45)
        dip = P.Plot((-3, 3, 1), (-0.5, 0.2, 0.1), width=6, height=0.9, grid=False, zero_line=False)
        dip.frame.set_opacity(0)
        line = dip.curve(xs, ys, color=S.AVG, width=6).next_to(g, DOWN, 0.6)
        self.play(FadeIn(g, shift=0.2 * UP), run_time=0.7)
        self.play(Create(line), run_time=1.2)
        self.finish(fade=0.6)
