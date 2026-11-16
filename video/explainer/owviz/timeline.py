"""Narration-locked scenes: every beat scene reads audio/timeline.json (written by assemble_audio.py) and schedules
its animations against the start/end of each spoken line, so the picture always matches the words.

    class B2(Beat):
        beat = "b2"
        def construct(self):
            self.at("b2c")                      # wait until line b2c starts (beat-local seconds)
            self.play(Create(axes), run_time=self.until("b2d", 1.2))   # finish by b2d, at most 1.2 s
            ...
            self.finish()                       # pad to the exact beat length

Data JSONs (data/extract.py) come from the same output folder: self.data("toi700").
"""
from __future__ import annotations

import json
import os
from pathlib import Path

from . import style as S

OUT = Path(os.environ.get("OW_OUT", Path.home() / "Projects/oddball-worlds/outputs/video/explainer_v1"))


class Beat(S.Base):
    beat = ""

    def setup(self):
        super().setup()
        tl = json.loads((OUT / "audio" / "timeline.json").read_text())
        b = tl["beats"][self.beat]
        self.dur = b["dur"]
        self.lines = {k: (v["start"] - b["start"], v["end"] - b["start"]) for k, v in b["lines"].items()}

    @property
    def now(self) -> float:
        return self.renderer.time

    def t(self, lid: str, which: str = "start") -> float:
        s, e = self.lines[lid]
        return s if which == "start" else e

    def at(self, lid: str | float, offset: float = 0.0):
        """Wait until the start of line `lid` (or an absolute beat time) + offset."""
        target = (self.t(lid) if isinstance(lid, str) else float(lid)) + offset
        if target - self.now > 1 / 60:
            self.wait(target - self.now)

    def until(self, lid: str | float, cap: float = 99.0, offset: float = 0.0, floor: float = 0.3) -> float:
        """A run_time that ends at line `lid`'s start (+ offset), capped at `cap`, never below `floor`."""
        target = (self.t(lid) if isinstance(lid, str) else float(lid)) + offset
        return max(floor, min(cap, target - self.now))

    def data(self, name: str):
        return json.loads((OUT / "data" / f"{name}.json").read_text())

    @property
    def facts(self) -> dict:
        """Numbers from the write-ups, each with its source: video/explainer/data/facts.json."""
        return json.loads((Path(__file__).resolve().parents[1] / "data" / "facts.json").read_text())

    @property
    def nums(self) -> dict:
        """Numbers recomputed from the light curves (data/extract.py): OUT/data/numbers.json."""
        return self.data("numbers")

    def finish(self, fade: float = 0.4):
        """Fade everything out so the scene ends exactly at the beat length."""
        rest = self.dur - self.now - fade
        if rest > 1 / 60:
            self.wait(rest)
        if self.mobjects:
            S.fade_all(self, run_time=max(0.1, min(fade, self.dur - self.now)))
        if self.dur - self.now > 1 / 60:
            self.wait(self.dur - self.now)
