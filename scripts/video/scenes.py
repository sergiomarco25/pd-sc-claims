"""The eleven scenes of the project video. Each scene is built once from the assets (scripts/video/data_prep.py) and
its timeline entry (narrate.py), then `draw(fr, t)` paints the scene at scene time t into an engine.Frame. Visual
events are timed to the narration lines (`self.L[k]` = start of line k, `self.at(k, frac)` = a point inside it)."""
import json
import textwrap
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw

import engine as E
from engine import (AMBER, CORAL, FAINT, INK, LIME, MUTED, OUTCOME, PALE, SKY, SLATE, TEAL, VIOLET, H, W,
                    Camera, ease, ease_out, fade, hexrgb, ramp, smooth)

A = None  # asset folder, set by load()
CLASS_COLORS = dict(E.CLASS_COLORS)
CLASS_COLORS.update({"Inhibitory neurons": hexrgb("#4DD0E1"), "DA neurons": hexrgb("#FFE082"),
                     "MSNs": hexrgb("#AED581"), "Ependymal": hexrgb("#B0BEC5"), "Immune (other)": hexrgb("#EF9A9A"),
                     "T cells": hexrgb("#F48FB1"), "Fibroblasts": hexrgb("#BCAAA4"), "SMC": hexrgb("#CE93D8")})
VERDICT_COLORS = {"Supported": TEAL, "Partly supported": hexrgb("#8FF0DC"), "Supported (no effect)": hexrgb("#7DD3C0"),
                  "Inconclusive": AMBER, "No effect": VIOLET, "Contradicted": CORAL, "Untested": SLATE}
VERDICT_ORDER = ["Supported", "Partly supported", "Supported (no effect)", "Inconclusive", "No effect", "Contradicted",
                 "Untested"]


def load(asset_dir):
    global A
    A = Path(asset_dir)


def J(name):
    return json.load(open(A / name))


def hsv(h, s=0.65, v=1.0):
    h = np.asarray(h) % 1.0
    i = np.floor(h * 6).astype(int) % 6
    f = h * 6 - np.floor(h * 6)
    p, q, t_ = v * (1 - s), v * (1 - s * f), v * (1 - s * (1 - f))
    r = np.choose(i, [v, q, p, p, t_, v])
    g = np.choose(i, [t_, v, v, q, p, p])
    b = np.choose(i, [p, p, t_, v, v, q])
    return np.stack([r, g, b], -1).astype(np.float32)


def fmt(n):
    return f"{int(round(n)):,}"


def nuclei():
    z = dict(np.load(A / "nuclei.npz", allow_pickle=True))
    lo, hi = np.percentile(z["xyz"], 1, axis=0), np.percentile(z["xyz"], 99, axis=0)
    z["xyz"] = (z["xyz"] - (lo + hi) / 2) / (hi - lo).max() * 2.2
    return z


class Scene:
    def __init__(self, entry):
        self.e = entry
        self.D = entry["dur"]
        self.L = [ln["start"] for ln in entry["lines"]]
        self.Le = [ln["start"] + ln["dur"] for ln in entry["lines"]]

    def at(self, k, frac=0.0):
        return self.L[k] + frac * (self.Le[k] - self.L[k])

    def word(self, k, phrase):
        """Approximate time the narrator says `phrase` in line k (by its character position)."""
        text = self.e["lines"][k]["text"]
        i = text.find(phrase)
        return self.at(k, max(i, 0) / max(len(text), 1))


# ===================================================================================================== 0 opening
class Opening(Scene):
    def __init__(self, entry):
        super().__init__(entry)
        z = nuclei()
        self.P = z["xyz"] * 1.7
        names = list(z["cls_names"])
        self.col = np.stack([CLASS_COLORS.get(names[c], MUTED) for c in z["cls"]])
        rng = np.random.default_rng(1)
        v = rng.standard_normal(self.P.shape)
        v /= np.linalg.norm(v, axis=1, keepdims=True)
        self.P0 = v * rng.uniform(9, 22, (len(v), 1))
        self.delay = rng.uniform(0, 2.2, len(v))
        self.spark = rng.random(len(v)) < 0.03

    def draw(self, fr, t):
        D = self.D
        u = ease(t - self.delay, 0.4, 6.0)[:, None]
        P = self.P0 * (1 - u) + self.P * u
        cam = Camera.orbit(-70 + 95 * ease(t, 0, D), 8 + 10 * ease(t, 0, D), 10.5 - 3.8 * ease(t, 0, D * 0.8),
                           target=(0, 0.05 - 0.25 * ease(t, self.L[1] - 1, self.L[1] + 1.5), 0))
        E.dust(fr, cam, t, inten=0.12)
        inten = 0.09 + 0.10 * (1 - u[:, 0])
        fr.points3d(cam, P, self.col, inten, 0.0032, max_r=4)
        fr.points3d(cam, P[self.spark], self.col[self.spark], 0.35 * (0.6 + 0.4 * np.sin(t * 3 + np.arange(self.spark.sum()))), 0.004, max_r=3)
        t0 = self.L[1] - 0.2
        a = fade(t, t0, t0 + 1.4, D - 1.4, D - 0.4)
        track = 2 + 26 * (1 - ease_out(t, t0, t0 + 2.4))
        fr.text((W / 2, 830), "Which findings hold up?", 96, "Bold", col=INK, alpha=a, anchor="mm", tracking=track)
        a2 = fade(t, t0 + 0.9, t0 + 2.2, D - 1.4, D - 0.4)
        fr.text((W / 2, 912), "Re-testing published single-cell claims, donor by donor", 36, "Light", col=MUTED,
                alpha=a2, anchor="mm")
        a3 = fade(t, t0 + 1.6, t0 + 2.8, D - 1.4, D - 0.4)
        fr.text((W / 2, 972), "PARKINSON'S DISEASE  ·  ALZHEIMER'S DISEASE", 20, "SemiBold", col=TEAL, alpha=a3,
                anchor="mm", tracking=7)


# ===================================================================================================== 1 the need
def paper_tex(p, donors, regions):
    im = E.rounded_tex(520, 300, border="#4FC3F7", border_alpha=0.55)
    d = ImageDraw.Draw(im)
    s = 2
    d.text((34 * s, 30 * s), f"{p['first_author']} et al. {p['year']}", font=E.font(30 * s, "Bold"), fill=(238, 242, 248))
    d.text((34 * s, 74 * s), str(p.get("journal_or_preprint") or "")[:34], font=E.font(20 * s, "Medium"),
           fill=(79, 195, 247))
    for i, ln in enumerate(textwrap.wrap(str(p.get("title") or ""), 44)[:3]):
        d.text((34 * s, (118 + 30 * i) * s), ln, font=E.font(19 * s, "Regular", "Text"), fill=(160, 170, 190))
    if donors:
        d.rounded_rectangle([34 * s, 232 * s, 250 * s, 270 * s], radius=19 * s, fill=(46, 230, 201, 40))
        d.text((50 * s, 251 * s), f"{donors} donors  ·  {regions}", font=E.font(17 * s, "SemiBold"),
               fill=(46, 230, 201), anchor="lm")
    return im


def claim_glyph(up, label):
    im = E.rounded_tex(380, 300, border="#2EE6C9" if up else "#FF5C7A", border_alpha=0.9)
    d = ImageDraw.Draw(im)
    s = 2
    c = (46, 230, 201) if up else (255, 92, 122)
    d.text((40 * s, 36 * s), label, font=E.font(26 * s, "Bold"), fill=(238, 242, 248))
    d.text((40 * s, 78 * s), "same gene, same cells", font=E.font(18 * s, "Regular"), fill=(140, 151, 173))
    cx, cy = 190 * s, 196 * s
    if up:
        d.polygon([(cx, cy - 70 * s), (cx - 52 * s, cy - 4 * s), (cx + 52 * s, cy - 4 * s)], fill=c)
        d.rectangle([cx - 18 * s, cy - 6 * s, cx + 18 * s, cy + 66 * s], fill=c)
    else:
        d.polygon([(cx, cy + 70 * s), (cx - 52 * s, cy + 4 * s), (cx + 52 * s, cy + 4 * s)], fill=c)
        d.rectangle([cx - 18 * s, cy - 66 * s, cx + 18 * s, cy + 6 * s], fill=c)
    return im


class Need(Scene):
    def __init__(self, entry):
        super().__init__(entry)
        papers = J("papers.json")
        facts = J("facts.json")
        dsinfo = {d["dataset"]: d for d in facts["pd"]["dataset_table"]}
        self.tex, self.n = [], len(papers)
        for p in papers:
            d = dsinfo.get(p["paper_id"])
            reg = str(d["regions"]).split(";") if d else []
            self.tex.append(paper_tex(p, d["n_donors"] if d else None,
                                      (reg[0] if len(reg) == 1 else f"{len(reg)} regions") if d else ""))
        donors = np.array([d["n_donors"] for d in facts["pd"]["dataset_table"]])
        self.median_donors = float(np.median(donors))
        nreg = np.array([len(str(d["regions"]).split(";")) for d in facts["pd"]["dataset_table"]])
        self.one_two = int((nreg <= 2).sum())
        self.nds = len(donors)
        rng = np.random.default_rng(4)
        self.phase = rng.uniform(0, 1, (self.n, 40))
        self.jit = rng.standard_normal((self.n, 40, 3)) * 0.12
        self.kind = rng.choice([TEAL, AMBER, CORAL, PALE], (self.n, 40), p=[0.4, 0.3, 0.1, 0.2])
        self.up, self.down = claim_glyph(True, "Study A"), claim_glyph(False, "Study B")

    def layout(self, i, t):
        ang = 2 * np.pi * i / self.n + 0.10 * t
        y = 1.6 * np.sin(i * 2.399) * 0.9
        R = 5.0
        c = np.array([R * np.sin(ang), y, R * np.cos(ang)])
        nrm = np.array([np.sin(ang), 0, np.cos(ang)])
        right = np.array([np.cos(ang), 0, -np.sin(ang)])
        return c, nrm, right

    def draw(self, fr, t):
        D = self.D
        t3 = self.L[2]
        cam = Camera.orbit(8 * np.sin(t * 0.12), 9 - 4 * ease(t, 0, D), 12.5 - 2.0 * ease(t, 0, t3))
        E.dust(fr, cam, t)
        dim = 1 - 0.75 * ease(t, t3, t3 + 1.6)
        order = []
        for i in range(self.n):
            c, nrm, right = self.layout(i, t)
            z = (c - cam.eye) @ cam.f
            order.append((z, i, c, nrm, right))
        # claims streaming out of every paper
        pts, cols, ints = [], [], []
        for z, i, c, nrm, right in order:
            ph = (self.phase[i] + t * 0.18) % 1.0
            P = c + nrm[None] * (0.3 + ph[:, None] * 3.2) + self.jit[i] * (1 + 3 * ph[:, None])
            P[:, 1] += ph * 0.8
            pts.append(P)
            cols.append(self.kind[i])
            ints.append(np.sin(np.pi * ph) * 0.9 * ease(t, 0.5, 3.0) * dim)
        fr.points3d(cam, np.concatenate(pts), np.concatenate(cols), np.concatenate(ints), 0.035, max_r=6)
        appear = [ease(t, 0.2 + 0.12 * k, 1.6 + 0.12 * k) for k in range(self.n)]
        for z, i, c, nrm, right in sorted(order, key=lambda r: -r[0]):
            facing = float(nrm @ -cam.f)
            if facing < 0.05:
                continue
            a = appear[i] * min(1, facing * 1.6) * (0.35 + 0.65 * dim) * float(np.clip((16 - z) / 8, 0.25, 1))
            fr.card(cam, self.tex[i], c, right * 1.05 * appear[i], np.array([0, 0.61, 0]) * appear[i], alpha=a)
        # stats panel (line 2)
        t2 = self.L[1]
        x0 = 1250
        fr.scrim(1180, 520, 1900, 960, 0.75 * fade(t, t2 + 0.6, t2 + 1.4, t3 - 0.2, t3 + 0.7), 60)
        for k, (big, small) in enumerate([(f"{self.median_donors:g}", "donors in the median dataset"),
                                          (f"{self.one_two} of {self.nds}", "datasets cover one or two regions"),
                                          (f"{self.nds}", "datasets, each with its own pipeline")]):
            ts = t2 + 0.9 + 1.6 * k
            a = fade(t, ts, ts + 0.8, t3 - 0.2, t3 + 0.7)
            dx = 40 * (1 - ease_out(t, ts, ts + 1.0))
            fr.text((x0 + dx, 640 + 112 * k), big, 64, "Bold", col=TEAL, alpha=a, anchor="ls")
            fr.text((x0 + dx, 676 + 112 * k), small, 26, "Regular", col=MUTED, alpha=a, anchor="ls")
        # two studies disagree (line 3)
        if t > t3:
            u = ease(t, t3 + 0.2, t3 + 2.0)
            for tex, side in ((self.up, -1), (self.down, 1)):
                c = cam.eye + cam.f * (7.4 - 1.2 * u) + cam.r * side * (1.25 + 2.5 * (1 - u)) + cam.u * 0.25
                rot = side * (0.6 * (1 - u) + 0.18 * np.sin(t * 0.8))
                right = (cam.r * np.cos(rot) + cam.f * np.sin(rot)) * 0.95
                fr.card(cam, tex, c, right, cam.u * 0.75, alpha=u)
            a = fade(t, t3 + 1.6, t3 + 2.4, D, D + 1)
            q = 1 + 0.06 * np.sin(t * 4)
            fr.text((W / 2, 470), "?", int(150 * q), "Bold", col=AMBER, alpha=a, anchor="mm")
            fr.scrim(560, 920, 1360, 1030, 0.7 * fade(t, t3 + 3.5, t3 + 4.5, D, D + 1), 40)
            fr.text((W / 2, 975), "the disease, or one cohort?", 40, "Medium", col=INK, alpha=fade(t, t3 + 3.5, t3 + 4.5, D, D + 1),
                    anchor="mm")


# ===================================================================================================== 2 donors
class Donors(Scene):
    def __init__(self, entry):
        super().__init__(entry)
        z = nuclei()
        self.P = z["xyz"] * 1.7
        names = list(z["cls_names"])
        self.ccol = np.stack([CLASS_COLORS.get(names[c], MUTED) for c in z["cls"]])
        self.donor = z["donor"].astype(int)
        nd = int(self.donor.max()) + 1
        self.nd = nd
        self.dcol = hsv(np.arange(nd) / nd * 0.92 + 0.03, 0.62, 1.0)[self.donor]
        counts = np.bincount(self.donor, minlength=nd)
        self.counts = counts
        dis = np.array(z["disease"]).astype(str)
        self.dis_donor = np.array([dis[self.donor == d][0] if (self.donor == d).any() else "" for d in range(nd)])
        self.focus = int(np.argsort(counts)[nd // 2])
        # donor spheres on a gently curved 8 x 4 grid
        order = np.lexsort((-counts, self.dis_donor))
        pos = np.zeros((nd, 3))
        for k, d in enumerate(order):
            r, c = divmod(k, 8)
            pos[d] = [(c - 3.5) * 0.9, (1.5 - r) * 0.9, -0.25 * ((c - 3.5) / 3.5) ** 2 * 3]
        self.pos = pos
        rng = np.random.default_rng(2)
        rad = 0.08 + 0.17 * np.sqrt(counts / counts.max())
        v = rng.standard_normal(self.P.shape)
        v /= np.linalg.norm(v, axis=1, keepdims=True)
        self.ball = pos[self.donor] + v * (rad[self.donor, None] * rng.random((len(v), 1)) ** 0.5)
        self.discol = {"PD": CORAL, "control": SKY}
        self.delay = rng.uniform(0, 1.2, len(v))

    def draw(self, fr, t):
        D = self.D
        tc = self.word(0, "yet they")
        t2, t3 = self.L[1], self.L[2]
        cam = Camera.orbit(20 + 50 * ease(t, 0, t3) - 70 * ease(t, t3, t3 + 3), 14 - 10 * ease(t, t3, t3 + 3),
                           5.2 + 0.8 * ease(t, t3, t3 + 3))
        E.dust(fr, cam, t)
        mix = ease(t, tc, tc + 1.6)[None] if np.ndim(t) else ease(t, tc, tc + 1.6)
        col = self.ccol * (1 - mix) + self.dcol * mix
        inten = np.full(len(col), 0.07, np.float32)
        # line 2: one person's nuclei light up
        hl = fade(t, t2 + 0.3, t2 + 1.2, t3 - 0.6, t3 + 0.4)
        isf = self.donor == self.focus
        inten = np.where(isf, 0.09 + 0.25 * hl, 0.09 * (1 - 0.75 * hl))
        u = ease(t - self.delay, t3 + 0.2, t3 + 3.0)[:, None]
        P = self.P * (1 - u) + self.ball * u
        if t > t3:
            dc = np.stack([self.discol.get(d, MUTED) for d in self.dis_donor])[self.donor]
            m = ease(t, t3 + 2.0, t3 + 3.4)
            col = col * (1 - m) + dc * m
        inten = inten * (1 + 1.4 * ease(t, t3 + 1.0, t3 + 3.0))
        fr.points3d(cam, P, col, inten, 0.0028 - 0.001 * ease(t, t3, t3 + 3), max_r=4)
        # counters
        a = fade(t, 0.6, 1.4, t3, t3 + 0.8)
        n = len(self.P) * ease_out(t, 0.8, 4.0)
        fr.text((96, 940), f"{fmt(n)} nuclei", 64, "Bold", col=INK, alpha=a, anchor="ls")
        fr.text((96, 984), "substantia nigra  ·  wang2024", 26, "Regular", col=MUTED, alpha=a, anchor="ls")
        a2 = fade(t, tc + 0.4, tc + 1.4, t3, t3 + 0.8)
        fr.text((700, 940), f"{self.nd} donors", 64, "Bold", col=AMBER, alpha=a2, anchor="ls")
        fr.text((700, 984), "each colour is one person", 26, "Regular", col=MUTED, alpha=a2, anchor="ls")
        a3 = hl * fade(t, t2 + 0.8, t2 + 1.6, t3 - 0.6, t3 + 0.2)
        fr.text((1824, 940), f"one person: {fmt(self.counts[self.focus])} nuclei", 34, "SemiBold", col=INK,
                alpha=a3, anchor="rs")
        fr.text((1824, 984), "not independent observations", 26, "Regular", col=MUTED, alpha=a3, anchor="rs")
        a4 = fade(t, t3 + 2.6, t3 + 3.6, D + 1, D + 2)
        fr.scrim(560, 800, 1360, 1050, 0.7 * a4, 50)
        fr.text((W / 2, 880), f"n = {self.nd} donors", 84, "Bold", col=INK, alpha=a4, anchor="mm")
        fr.text((W / 2, 950), f"not {fmt(len(self.P))} nuclei", 34, "Light", col=MUTED, alpha=a4, anchor="mm")
        for k, (lab, c) in enumerate((("Parkinson's disease", CORAL), ("control", SKY))):
            x = W / 2 - 170 + 260 * k
            fr.splat([x - 16], [1010], c, 2.0 * a4, 5)
            fr.text((x, 1010), lab, 24, "Medium", col=MUTED, alpha=a4, anchor="lm")


# ===================================================================================================== 3 claims
FIELDS = [("CLAIM", "ma2025-C11"), ("WHAT CHANGES", "SPP1  ·  CSTB  ·  CTSD expression"), ("DIRECTION", "increased"),
          ("CELLS", "activated microglia"), ("REGIONS", "substantia nigra  ·  cingulate cortex"),
          ("COMPARISON", "Parkinson's disease vs control"), ("SOURCE", "“…concordantly differentially increased in both regions…”")]


def claim_card_tex(n_show, glow=0.0):
    w, h, s = 860, 640, 2
    im = E.rounded_tex(w, h, border="#2EE6C9", border_alpha=0.6 + 0.4 * glow)
    d = ImageDraw.Draw(im)
    for k, (lab, val) in enumerate(FIELDS[:n_show]):
        y = (44 + 80 * k) * s
        d.text((44 * s, y), lab, font=E.font(17 * s, "SemiBold"), fill=(46, 230, 201))
        f = E.font((30 if k else 34) * s, "Bold" if k == 0 else "Medium")
        if lab == "DIRECTION":
            d.polygon([(46 * s, y + 62 * s), (60 * s, y + 34 * s), (74 * s, y + 62 * s)], fill=(46, 230, 201))
            d.text((88 * s, y + 26 * s), val, font=f, fill=(238, 242, 248))
        elif lab == "SOURCE":
            d.text((44 * s, y + 28 * s), val, font=E.font(23 * s, "Italic", "Text"), fill=(200, 208, 222))
        else:
            d.text((44 * s, y + 26 * s), val, font=f, fill=(238, 242, 248))
    return im


class Claims(Scene):
    def __init__(self, entry):
        super().__init__(entry)
        self.words = "concordantly differentially increased in both regions, such as SPP1, CSTB".split()
        rng = np.random.default_rng(5)
        n = 377
        g = np.arange(n)
        self.wall = np.c_[(g % 29 - 14) * 0.42, (g // 29 - 6) * 0.30, -4 - rng.random(n) * 0.6]
        self.wall_col = rng.choice([TEAL, AMBER, CORAL, PALE, SLATE], n, p=[0.36, 0.28, 0.02, 0.06, 0.28])
        self.tw = rng.uniform(0, 2 * np.pi, n)
        self.stream = rng.random((900, 3))
        self.texs = {}

    def tex(self, k, g):
        key = (k, round(g, 1))
        if key not in self.texs:
            self.texs[key] = claim_card_tex(k, g)
        return self.texs[key]

    def draw(self, fr, t):
        D = self.D
        t2 = self.L[1]
        cam = Camera.orbit(-14 + 22 * ease(t, 0, D), 4, 7.4 - 0.8 * ease(t, 0, D))
        E.dust(fr, cam, t)
        # wall of all claims behind
        aw = ease(t, 0.5, 3.0)
        tw = 0.5 + 0.5 * np.sin(t * 2 + self.tw)
        fr.points3d(cam, self.wall + [0, 0, 0], self.wall_col, (0.25 + 0.35 * tw) * aw, 0.03, max_r=5)
        # quote words drift in at left, then stream into the card
        wa = fade(t, 0.8, 1.8, t2 - 0.4, t2 + 0.6)
        f = E.font(46, "Italic", "Text")
        lines = [self.words[:3], self.words[3:]]
        i = 0
        drift = 10 * np.sin(t * 0.5)
        for li, ws in enumerate(lines):
            x = 150 + drift
            for w in ws:
                ta = 1.0 + 0.22 * i
                a = smooth(ramp(t, ta, ta + 0.6)) * wa
                dy = 18 * (1 - ease_out(t, ta, ta + 0.8))
                s_ = ("“" if i == 0 else "") + w + ("…”" if i == len(self.words) - 1 else "")
                fr.text((x, 330 + 70 * li + dy), s_, 46, "Italic", family="Text", col=INK, alpha=a, anchor="ls")
                x += f.getlength(s_ + " ")
                i += 1
        fr.text((150, 250), "MA ET AL. 2025, RESULTS", 22, "SemiBold", col=TEAL, alpha=wa, anchor="ls", tracking=4)
        # particles from words to card
        ts = t2 - 1.2
        if ts - 0.5 < t < t2 + 3:
            ph = (self.stream[:, 0] + (t - ts) * 0.9) % 1.0
            alive = ramp(t, ts, ts + 0.6) * (1 - ramp(t, t2 + 1.5, t2 + 3))
            x0, y0 = 160 + 700 * self.stream[:, 1], 300 + 90 * self.stream[:, 2]
            x1, y1 = 1050 + 500 * self.stream[:, 1], 300 + 480 * self.stream[:, 2]
            k = smooth(ph)
            fr.splat(x0 + (x1 - x0) * k, y0 + (y1 - y0) * k - 120 * np.sin(np.pi * ph), TEAL,
                     0.6 * np.sin(np.pi * ph) * alive, 1.2)
        # the card
        ca = ease(t, t2 - 1.0, t2 + 0.4)
        n_show = 1 + int(np.clip((t - t2) / max(self.Le[1] - t2, 1) * (len(FIELDS) + 0.5), 0, len(FIELDS) - 1))
        glow = 0.5 + 0.5 * np.sin(t * 2)
        tex = self.tex(n_show if t > t2 else 1, glow)
        c = np.array([0.95, 0.02, 0.4])
        rot = 0.35 * (1 - ca) - 0.12 + 0.05 * np.sin(t * 0.6)
        right = np.array([np.cos(rot), 0, -np.sin(rot)]) * 1.6 * (0.6 + 0.4 * ca)
        up = np.array([0, 1.19, 0]) * (0.6 + 0.4 * ca)
        fr.card(cam, tex, c, right, up, alpha=ca)
        # counter
        a = fade(t, self.word(1, "with a short") - 0.5, self.word(1, "with a short") + 0.5, D, D + 1)
        fr.text((96, 980), "581 claims  ·  26 papers  ·  2 fields", 44, "Bold", col=INK, alpha=a * aw, anchor="ls")
        fr.text((96, 1020), "Parkinson's disease 377  ·  Alzheimer's disease 204", 24, "Regular", col=MUTED, alpha=a * aw, anchor="ls")


# ===================================================================================================== 4 harmonise
class Harmonise(Scene):
    def __init__(self, entry):
        super().__init__(entry)
        comp = J("composition.json")
        facts = J("facts.json")
        dsinfo = {d["dataset"]: d for d in facts["pd"]["dataset_table"]}
        self.names = sorted(comp, key=lambda d: -dsinfo.get(d, {}).get("n_donors", 0))
        rng = np.random.default_rng(9)
        self.blobs = []
        for k, ds in enumerate(self.names):
            cc = {c: v for c, v in comp[ds].items() if v > 0}
            tot = sum(cc.values())
            n = int(np.clip(600 + 1600 * np.sqrt(dsinfo.get(ds, {}).get("n_donors", 10) / 400), 600, 2200))
            # sphere sectors by class share (real composition), sorted by share
            cls = sorted(cc, key=lambda c: -cc[c])
            frac = np.array([cc[c] / tot for c in cls])
            lab = rng.choice(len(cls), n, p=frac)
            edges = np.concatenate([[0], np.cumsum(frac)])
            lon = (edges[lab] + rng.random(n) * frac[lab]) * 2 * np.pi
            lat = np.arcsin(rng.uniform(-1, 1, n)) * 0.9
            r = 0.42 * rng.random(n) ** 0.25
            S = np.c_[r * np.cos(lat) * np.sin(lon), r * np.sin(lat), r * np.cos(lat) * np.cos(lon)]
            raw = rng.standard_normal((n, 3)) * [0.45, 0.25, 0.35]
            raw = raw @ np.linalg.qr(rng.standard_normal((3, 3)))[0]
            start = rng.uniform([-6, -2.6, -5], [6, 2.6, 2])
            gx, gy = k % 6, k // 6
            goal = np.array([(gx - 2.5) * 1.45, (1 - gy) * 1.35, 0])
            col = np.stack([CLASS_COLORS.get(cls[i], MUTED) for i in lab])
            self.blobs.append({"ds": ds, "S": S, "raw": raw, "start": start, "goal": goal, "col": col,
                               "hue": hsv(k / 18 + 0.02, 0.45, 0.9), "donors": dsinfo.get(ds, {}).get("n_donors", 0),
                               "spin": rng.uniform(-0.6, 0.6, 3)})
        self.total_nuclei = sum(sum(v.values()) for v in comp.values())
        self.donors = facts["pd"]["donors"]
        self.nreg = len(facts["pd"]["regions"])

    def draw(self, fr, t):
        D = self.D
        ta, tb = 4.5, 9.5
        t2 = self.L[1]
        cam = Camera.orbit(25 * np.cos(t * 0.15) * (1 - ease(t, ta, tb)), 6 + 4 * (1 - ease(t, ta, tb)),
                           11.5 - 1.8 * ease(t, ta, tb) + 1.2 * ease(t, t2, t2 + 3), target=(0, -0.1 - 0.6 * ease(t, t2, t2 + 3), 0))
        E.dust(fr, cam, t)
        u = ease(t, ta, tb)
        m = ease(t, tb - 1.5, tb + 1.0)
        allP, allC = [], []
        for k, b in enumerate(self.blobs):
            uk = ease(t, ta + 0.12 * k, tb - 1.8 + 0.12 * k)
            ang = b["spin"] * t * (1 - uk)
            c, s_ = np.cos(ang), np.sin(ang)
            Rz = np.array([[c[2], -s_[2], 0], [s_[2], c[2], 0], [0, 0, 1]])
            Ry = np.array([[c[1], 0, s_[1]], [0, 1, 0], [-s_[1], 0, c[1]]])
            shape = (b["raw"] @ (Rz @ Ry).T) * (1 - m) + b["S"] * m
            ctr = b["start"] * (1 - uk) + b["goal"] * uk + np.array([0, 0.08 * np.sin(t + k), 0])
            allP.append(ctr + shape * (1.0 + 0.05 * np.sin(t * 2 + k)))
            allC.append(b["hue"] * (1 - m) + b["col"] * m)
            # dataset label
            x, y, z, _ = cam.project(ctr[None] + [0, -0.62, 0])
            a = 0.85 * ease(t, 0.5 + 0.1 * k, 1.5 + 0.1 * k) * (1 - 0.5 * ease(t, t2, t2 + 1))
            fr.text((float(x[0]), float(y[0])), b["ds"], 20 if uk > 0.5 else 22, "SemiBold", col=INK if uk > 0.5 else MUTED,
                    alpha=a, anchor="mm")
            fr.text((float(x[0]), float(y[0]) + 24), f"{b['donors']} donors", 17, "Regular", col=MUTED,
                    alpha=a * uk, anchor="mm")
        fr.points3d(cam, np.concatenate(allP), np.concatenate(allC), 0.30, 0.007, max_r=4)
        fr.text((W / 2, 150), "the Parkinson's disease corpus", 26, "Medium", col=MUTED, alpha=fade(t, 0.5, 1.5, D - 1, D), anchor="mm")
        # caption for the common format
        a = fade(t, tb - 0.5, tb + 0.6, t2 - 0.3, t2 + 0.5)
        fr.text((W / 2, 1000), "one schema  ·  the same cell classes  ·  checked with marker genes", 30, "Medium",
                col=INK, alpha=a, anchor="mm")
        # counters (line 2)
        for k, (val, lab) in enumerate(((18, "public datasets"), (self.donors, "donors"), (self.nreg, "brain regions"),
                                        (self.total_nuclei / 1e6, "million nuclei"))):
            ts = self.word(1, ["eighteen", "nine hundred", "fifteen", "fifteen"][k]) - 0.3 + 0.5 * (k == 3)
            a = fade(t, ts, ts + 0.7, D + 1, D + 2)
            v = val * ease_out(t, ts, ts + 1.6)
            s = f"{v:.1f}" if k == 3 else fmt(v)
            x = 330 + 420 * k
            fr.text((x, 930), s, 72, "Bold", col=TEAL, alpha=a, anchor="ms")
            fr.text((x, 972), lab, 26, "Regular", col=MUTED, alpha=a, anchor="ms")


# ===================================================================================================== 5 re-test
class Retest(Scene):
    def __init__(self, entry):
        super().__init__(entry)
        m = np.load(A / "matrix.npz", allow_pickle=True)
        self.code, self.az, self.cols = m["code"], m["az"], list(m["cols"])
        nr, nc = self.code.shape
        self.nr, self.nc = nr, nc
        rr, cc = np.meshgrid(np.arange(nr), np.arange(nc), indexing="ij")
        self.base = np.c_[(cc.ravel() - (nc - 1) / 2) * 0.55, np.zeros(rr.size), -rr.ravel() * 0.20]
        self.c = self.code.ravel()
        self.h = 0.06 + 0.09 * self.az.ravel()
        self.facts = J("facts.json")["pd"]
        self.act = 1.0 + 9.0 * (rr.ravel() / nr) + 0.5 * (cc.ravel() / nc)

    def draw(self, fr, t):
        D = self.D
        t2 = self.L[1]
        zc = -2 - 22 * ease(t, 0, D)
        cam = Camera(eye=(6.0 - 4 * ease(t, 0, D), 3.2 + 1.2 * ease(t, t2, D), zc + 7.5), target=(0, 0.2, zc - 4), fov=44)
        E.dust(fr, cam, t, spread=14)
        # floor: untested cells as faint dots, rails between datasets
        test = self.c > 0
        fr.points3d(cam, self.base[~test], FAINT, 0.10, 0.012, max_r=2.5, depth_fade=(2, 40))
        # light pillars for tests
        g = ease_out(t - self.act[test], 0, 0.7)
        on = g > 0.01
        idx = np.where(test)[0][on]
        gg = g[on]
        top = self.base[idx] + np.c_[np.zeros(len(idx)), self.h[idx] * gg, np.zeros(len(idx))]
        col = np.stack([OUTCOME.get(k, SLATE) for k in range(5)])[self.c[idx].astype(int)]
        flash = 1 + 2.5 * np.exp(-(t - self.act[test][on]) * 4)
        nseg = 6
        for s in range(nseg):
            f = (s + 0.5) / nseg
            P = self.base[idx] * (1 - f) + top * f
            fr.points3d(cam, P, col, 0.30 * flash, 0.010, max_r=4, depth_fade=(2, 45))
        fr.points3d(cam, top, col, 0.75 * flash, 0.020, max_r=7, depth_fade=(2, 45))
        # dataset names along the near edge
        a = fade(t, 0.8, 2.0, t2 - 0.5, t2 + 0.5)
        fr.scrim(0, 930, 1920, 1080, 0.55 * fade(t, t2 - 0.4, t2 + 0.4, D + 1, D + 2), 50)
        z0 = min(zc + 3.0, 0)
        for j, ds in enumerate(self.cols):
            x, y, z, _ = cam.project(np.array([[(j - (self.nc - 1) / 2) * 0.55, 0, z0]]))
            if np.isfinite(x[0]):
                fr.text((float(x[0]), float(y[0]) + 26), ds, 15, "Medium", col=MUTED, alpha=a * 0.9, anchor="mm")
        # counter and legend
        n = self.facts["tests"] * ease(t, 1.0, 11.0)
        fr.scrim(1300, 60, 1920, 230, 0.6 * ease(t, 0.8, 1.8), 50)
        fr.text((W - 96, 150), fmt(n), 76, "Bold", col=INK, alpha=ease(t, 0.8, 1.8), anchor="rs")
        fr.text((W - 96, 190), "tests of published Parkinson's claims", 26, "Regular", col=MUTED, alpha=ease(t, 0.8, 1.8), anchor="rs")
        oc = self.facts["outcomes"]
        items = [("reproduced", OUTCOME[4], oc.get("reproduced", 0)), ("same direction only", OUTCOME[3], oc.get("direction_only", 0)),
                 ("not reproduced", OUTCOME[2], oc.get("not_reproduced", 0)), ("contradicted", OUTCOME[1], oc.get("contradicted", 0))]
        for k, (lab, c, n) in enumerate(items):
            ts = self.word(1, ["reproduced", "same direction", "not reproduced", "contradicted"][k]) - 0.2
            a = fade(t, ts, ts + 0.6, D + 1, D + 2)
            x = 120 + 440 * k
            fr.splat([x], [1000], c, 3.0 * a, 7)
            fr.text((x + 26, 988), fmt(n), 40, "Bold", col=INK, alpha=a, anchor="ls")
            fr.text((x + 26, 1024), lab, 24, "Regular", col=MUTED, alpha=a, anchor="ls")


# ===================================================================================================== 6 rating
class Rating(Scene):
    def __init__(self, entry):
        super().__init__(entry)
        f = J("forest.json")
        self.rows = sorted(f["rows"], key=lambda r: -r["effect"])
        self.pooled = f["pooled"]
        self.n = len(self.rows)
        rng = np.random.default_rng(8)
        self.flow = rng.random((self.n, 60))

    def X(self, v):
        return v * 2.7 - 1.2

    def draw(self, fr, t):
        D = self.D
        t2, t3 = self.L[1], self.L[2]
        cam = Camera.orbit(-32 + 30 * ease(t, 0.5, t2) - 18 * ease(t, t3, t3 + 2.5), 6 + 4 * ease(t, t3, t3 + 2.5),
                           8.6 + 1.6 * ease(t, t3, t3 + 2.5), target=(0.6 * ease(t, t3, t3 + 2.5), -0.15, 0), fov=40)
        E.dust(fr, cam, t)
        ys = np.linspace(1.75, -1.35, self.n)
        zs = np.linspace(-0.6, 0.6, self.n) * (1 - ease(t, 0.5, t2))
        # zero line and axis
        a0 = ease(t, 0.5, 1.5)
        fr.line3d(cam, [[self.X(0), 2.0, 0]], [[self.X(0), -2.25, 0]], MUTED, 0.5 * a0, 0.8)
        fr.line3d(cam, [[self.X(-0.5), -2.25, 0]], [[self.X(1.6), -2.25, 0]], FAINT, 0.6 * a0, 0.7)
        x, y, _, _ = cam.project(np.array([[self.X(-0.3), -2.45, 0], [self.X(1.15), -2.45, 0]]))
        fr.text((float(x[0]), float(y[0])), "lower in PD", 22, "Medium", col=MUTED, alpha=a0, anchor="mm")
        fr.text((float(x[1]), float(y[1])), "higher in PD", 22, "Medium", col=MUTED, alpha=a0, anchor="mm")
        fr.line2d(float(x[0]) - 70, float(y[0]), float(x[0]) - 110, float(y[0]), MUTED, 0.9 * a0, 0.8)
        fr.line2d(float(x[1]) + 70, float(y[1]), float(x[1]) + 110, float(y[1]), MUTED, 0.9 * a0, 0.8)
        conv = ease(t, t2 + 0.5, t2 + 3.5)
        for i, r in enumerate(self.rows):
            ti = 1.2 + 0.32 * i
            g = ease_out(t, ti, ti + 0.9)
            if g <= 0.01:
                continue
            e, se = r["effect"], r["se"]
            lo, hi = e - 1.96 * se, e + 1.96 * se
            col = OUTCOME.get({"reproduced": 4, "direction_only": 3, "not_reproduced": 2, "contradicted": 1}.get(r["outcome"], 2))
            mid = self.X(e)
            a = np.array([[mid + (self.X(lo) - mid) * g, ys[i], zs[i]]])
            b = np.array([[mid + (self.X(hi) - mid) * g, ys[i], zs[i]]])
            dimr = 1 - 0.35 * conv
            fr.line3d(cam, a, b, col, 1.3 * dimr, 1.1)
            size = 0.04 + 0.05 * np.sqrt((r["n_case"] + (r["n_ref"] or 0)) / 400)
            fr.points3d(cam, np.array([[mid, ys[i], zs[i]]]), col, 2.0 * g * dimr, size, max_r=12)
            xl, yl, _, _ = cam.project(np.array([[self.X(-0.62), ys[i], zs[i]]]))
            fr.text((float(xl[0]), float(yl[0])), r["dataset"], 21, "Medium", col=MUTED, alpha=g * dimr, anchor="rm")
            # evidence flowing into the pooled estimate
            if 0 < conv < 1 and self.pooled:
                ph = (self.flow[i] + t * 0.8) % 1
                k = smooth(ph)[:, None]
                P0 = np.array([mid, ys[i], zs[i]])
                P1 = np.array([self.X(self.pooled["est"]), -1.85, 0])
                P = P0 * (1 - k) + P1 * k + np.c_[np.zeros(60), 0.25 * np.sin(np.pi * k[:, 0]), np.zeros(60)]
                fr.points3d(cam, P, col, 0.5 * np.sin(np.pi * ph) * (1 - conv * 0.6), 0.02, max_r=4)
        # pooled diamond
        if self.pooled and conv > 0:
            pe, pl, ph_ = self.pooled["est"], self.pooled["lo"], self.pooled["hi"]
            s = ease_out(t, t2 + 1.5, t2 + 3.2)
            pts = np.array([[self.X(pl), -1.85, 0], [self.X(pe), -1.85 + 0.16 * s, 0], [self.X(ph_), -1.85, 0],
                            [self.X(pe), -1.85 - 0.16 * s, 0]])
            pts[:, 0] = self.X(pe) + (pts[:, 0] - self.X(pe)) * s
            x, y, _, _ = cam.project(pts)
            fr.polygon(list(zip(x, y)), TEAL, alpha=0.9 * s)
            fr.line3d(cam, pts, np.roll(pts, -1, 0), TEAL, 1.2 * s, 1.0)
            xl, yl, _, _ = cam.project(np.array([[self.X(-0.62), -1.85, 0], [self.X(ph_) + 0.15, -1.85, 0]]))
            fr.text((float(xl[0]), float(yl[0])), "pooled", 22, "Bold", col=TEAL, alpha=s, anchor="rm")
            fr.text((float(xl[1]), float(yl[1])), f"{pe:.2f}  [{pl:.2f}, {ph_:.2f}]", 22, "SemiBold", col=INK,
                    alpha=s, anchor="lm")
        # header
        ah = fade(t, 0.5, 1.5, D + 1, D + 2)
        fr.text((W / 2, 92), "SPP1 · CSTB · CTSD  ↑  in activated microglia", 40, "Bold", col=INK, alpha=ah, anchor="mm")
        fr.text((W / 2, 140), f"ma2025-C11  ·  Parkinson's disease vs control  ·  {self.n} datasets", 24,
                "Regular", col=MUTED, alpha=ah, anchor="mm")
        # verdict badge
        tb = self.word(1, "rated") - 0.2
        ab = ease_out(t, tb, tb + 0.8)
        if ab > 0:
            bx, by = 1560, 300
            fr.text((bx, by), "SUPPORTED", 44, "Black", col=TEAL, alpha=ab, anchor="mm", tracking=6 * (2 - ab))
            fr.text((bx, by + 50), "HIGH CERTAINTY", 22, "SemiBold", col=INK, alpha=ab, anchor="mm", tracking=6)
            for k in range(4):
                fr.splat([bx - 54 + 36 * k], [by + 92], TEAL, 3.2 * ease_out(t, tb + 0.4 + 0.2 * k, tb + 0.8 + 0.2 * k), 8)
        # GRADE factors (line 3)
        chips = [("Inconsistency", "datasets disagree"), ("Indirectness", "other regions or cells"),
                 ("Imprecision", "too few donors"), ("Dependence", "the source cohort")]
        meter = 4
        for k, (big, small) in enumerate(chips):
            ts = t3 + 0.6 + 1.5 * k
            a = fade(t, ts, ts + 0.6, D - 0.5, D + 0.5)
            on = ease_out(t, ts, ts + 0.6)
            meter -= on * 0.75
            x, y = 1560, 520 + 96 * k
            fr.text((x - 190, y), big, 30, "Bold", col=AMBER, alpha=a, anchor="lm")
            fr.text((x - 190, y + 34), small, 22, "Regular", col=MUTED, alpha=a, anchor="lm")
            fr.splat([x - 214], [y + 4], AMBER, 2.5 * a, 6)
        am = fade(t, t3 + 0.4, t3 + 1.0, D - 0.5, D + 0.5)
        fr.text((1560, 940), "certainty", 22, "SemiBold", col=MUTED, alpha=am, anchor="mm", tracking=4)
        for k in range(4):
            lit = np.clip(meter - k, 0, 1)
            fr.splat([1506 + 36 * k], [985], TEAL * lit + FAINT * (1 - lit), 3.0 * am, 8)


# ===================================================================================================== 7 results
def ring_points(counts, order, r0=1.45, r1=2.35, per=70, seed=0):
    rng = np.random.default_rng(seed)
    tot = sum(counts.get(k, 0) for k in order)
    out, a0 = [], 0.0
    for k in order:
        n = counts.get(k, 0)
        if not n:
            continue
        span = 2 * np.pi * n / tot
        m = int(per * n)
        ang = a0 + rng.random(m) * span
        r = np.sqrt(rng.uniform(r0 ** 2, r1 ** 2, m))
        h = rng.random(m)
        out.append({"k": k, "n": n, "ang": ang, "r": r, "h": h, "mid": a0 + span / 2, "span": span})
        a0 += span + 0.02
    return out


class Results(Scene):
    def __init__(self, entry):
        super().__init__(entry)
        f = J("facts.json")
        self.pd = f["pd"]["verdicts"]
        self.ad = f["ad"]["verdicts"]
        self.adf = f["ad"]
        self.npd = f["pd"]["claims"]
        self.rp = ring_points(self.pd, VERDICT_ORDER, per=90, seed=1)
        self.ra = ring_points(self.ad, VERDICT_ORDER, per=90, seed=2)

    def ring(self, fr, cam, segs, center, t, rise, height=0.55, spin=0.0, scale=1.0, inten=0.11):
        Ps, Cs = [], []
        for s in segs:
            g = rise.get(s["k"], 0.0)
            if g <= 0.01:
                continue
            ang = s["ang"] + spin
            hh = s["h"] * height * (0.25 + 0.75 * g) * (1.0 if s["k"] != "Untested" else 0.35)
            P = np.c_[np.cos(ang) * s["r"], hh, np.sin(ang) * s["r"]] * scale + center
            Ps.append(P)
            Cs.append(np.broadcast_to(VERDICT_COLORS[s["k"]], (len(P), 3)) * (0.5 + 0.5 * g))
        if Ps:
            fr.points3d(cam, np.concatenate(Ps), np.concatenate(Cs), inten, 0.012, max_r=4)

    def draw(self, fr, t):
        D = self.D
        t2, t3 = self.L[1], self.L[2]
        pull = ease(t, t3, t3 + 2.5)
        cam = Camera.orbit(10 * np.sin(t * 0.1), 36 - 6 * pull, 8.6 + 3.4 * pull, target=(1.9 * pull, 0.35, 0), fov=40)
        E.dust(fr, cam, t)
        spin = 0.06 * t
        rise = {"Supported": ease_out(t, self.word(0, "one hundred and thirty-six"), self.word(0, "one hundred and thirty-six") + 1.2),
                "Partly supported": ease_out(t, self.word(0, "are supported") + 0.6, self.word(0, "are supported") + 1.6),
                "Inconclusive": ease_out(t, self.word(0, "one hundred and four"), self.word(0, "one hundred and four") + 1.2),
                "No effect": ease_out(t, self.word(0, "handful"), self.word(0, "handful") + 1.2),
                "Contradicted": ease_out(t, self.word(0, "contradicted"), self.word(0, "contradicted") + 1.2),
                "Untested": ease_out(t, t2 + 0.3, t2 + 1.8)}
        base_rise = ease_out(t, 0.3, 1.5) * 0.15
        rise = {k: max(v, base_rise) for k, v in rise.items()}
        pdc = np.array([-2.4 * pull, 0, 0])
        self.ring(fr, cam, self.rp, pdc, t, rise, spin=spin)
        # centre label
        x, y, _, _ = cam.project(pdc[None] + [[0, 0.3, 0]])
        fr.text((float(x[0]), float(y[0])), fmt(self.npd * ease_out(t, 0.3, 2.0)), 72, "Bold", col=INK,
                alpha=ease(t, 0.3, 1.2), anchor="mm")
        fr.text((float(x[0]), float(y[0]) + 52), "published PD claims", 22, "Medium", col=MUTED, alpha=ease(t, 0.3, 1.2), anchor="mm")
        # legend with counts
        la = 1 - pull
        k_shown = 0
        for k in VERDICT_ORDER:
            n = self.pd.get(k, 0)
            if not n:
                continue
            a = ease(t, 0, 1) * min(1, rise.get(k, 0) / 0.3) * la if rise.get(k, 0) > base_rise + 0.01 else 0
            y = 330 + 64 * k_shown
            fr.splat([110], [y], VERDICT_COLORS[k], 3.0 * a, 7)
            fr.text((136, y), f"{n}", 36, "Bold", col=INK, alpha=a, anchor="lm")
            fr.text((216, y), k.lower(), 26, "Regular", col=MUTED, alpha=a, anchor="lm")
            k_shown += 1
        a = fade(t, t2 + 1.8, t2 + 2.8, t3, t3 + 0.8)
        fr.text((W - 110, 960), "untested ≠ false", 44, "Bold", col=INK, alpha=a, anchor="rs")
        fr.text((W - 110, 1004), "no other dataset can test them yet", 26, "Regular", col=MUTED, alpha=a, anchor="rs")
        # AD ring
        if t > t3:
            adc = np.array([3.6, 0, 0.4])
            g = ease_out(t, t3 + 1.0, t3 + 3.0)
            rad = {k: g for k in VERDICT_ORDER}
            self.ring(fr, cam, self.ra, adc, t, rad, spin=-spin, scale=0.78)
            x, y, _, _ = cam.project(np.array([pdc + [0, -0.6, 2.6], adc + [0, -0.6, 2.2]]))
            fr.text((float(x[0]), float(y[0])), "Parkinson's disease", 30, "Bold", col=INK, alpha=g, anchor="mm")
            fr.text((float(x[0]), float(y[0]) + 38), f"{self.npd} claims  ·  18 papers  ·  18 datasets", 22, "Regular",
                    col=MUTED, alpha=g, anchor="mm")
            fr.text((float(x[1]), float(y[1])), "Alzheimer's disease", 30, "Bold", col=INK, alpha=g, anchor="mm")
            fr.text((float(x[1]), float(y[1]) + 38), f"{self.adf['claims']} claims  ·  {self.adf['papers']} papers  ·  "
                    f"{self.adf['datasets']} datasets", 22, "Regular", col=MUTED, alpha=g, anchor="mm")
            ta = self.word(2, "with only") - 0.2
            a = fade(t, ta, ta + 0.8, D, D + 1)
            fr.text((W / 2, 140), "one framework  ·  two applications", 34, "Medium", col=TEAL, alpha=a,
                    anchor="mm")


# ===================================================================================================== 8 robustness
class Robustness(Scene):
    def __init__(self, entry):
        super().__init__(entry)
        c = J("calibration.json")
        hr, hs = np.array(c["random"]["hist"], float), np.array(c["score"]["hist"], float)
        self.dr, self.ds = hr / hr.mean(), hs / hs.mean()
        self.sr, self.ss = c["random"]["share05"], c["score"]["share05"]
        self.methods = ["edgeR (primary)", "limma-voom", "DESeq2", "Wilcoxon", "camera", "propeller"]
        rng = np.random.default_rng(12)
        self.beam = rng.random((500, 3))

    def bars(self, fr, cam, dens, col, t0, t, inten=1.0, zoff=0.0):
        nb = len(dens)
        for i, d in enumerate(dens):
            g = ease_out(t, t0 + 0.05 * i, t0 + 0.05 * i + 0.9)
            if g <= 0.01:
                continue
            x = (i - (nb - 1) / 2) * 0.32
            h = 0.9 * d * g
            n = max(3, int(h / 0.035))
            for dx in (-0.08, 0, 0.08):
                for dz in (-0.08, 0, 0.08):
                    P = np.c_[np.full(n, x + dx), np.linspace(0, h, n), np.full(n, zoff + dz)]
                    fr.points3d(cam, P, col, 0.06 * inten, 0.012, max_r=3)
            fr.points3d(cam, np.array([[x, h, zoff]]), col, 0.9 * inten * g, 0.05, max_r=10)

    def draw(self, fr, t):
        D = self.D
        t2, t3 = self.L[1], self.L[2]
        to_mv = ease(t, t3, t3 + 2.6)
        cam = Camera.orbit(-28 + 16 * ease(t, 0, t3) + 40 * to_mv, 16 + 10 * to_mv, 7.6 + 1.0 * to_mv,
                           target=(0, 0.7 - 0.4 * to_mv, 0), fov=40)
        E.dust(fr, cam, t)
        hist_a = 1 - ease(t, t3 + 0.2, t3 + 1.6)
        tm = self.word(1, "We replaced") - 0.3
        u = ease(t, tm, tm + 1.8)
        dens = self.dr * (1 - u) + self.ds * u
        col = CORAL * (1 - u) + TEAL * u
        if hist_a > 0.01:
            self.bars(fr, cam, dens, col, 0.8, t, inten=hist_a)
            # expected level: glass line at density 1
            g = ease(t, 2.0, 3.0) * hist_a
            fr.line3d(cam, [[-3.4, 0.9, 0]], [[3.4, 0.9, 0]], INK, 0.45 * g, 0.8)
            x, y, _, _ = cam.project(np.array([[3.5, 0.9, 0], [-3.2, -0.25, 0], [3.2, -0.25, 0], [-3.04, 0.9 * dens[0] + 0.2, 0]]))
            fr.text((float(x[0]) + 10, float(y[0])), "expected with no real difference", 20, "Medium", col=MUTED, alpha=g, anchor="lm")
            fr.text((float(x[1]), float(y[1]) + 26), "p = 0", 18, "Regular", col=MUTED, alpha=g, anchor="mm")
            fr.text((float(x[2]), float(y[2]) + 26), "p = 1", 18, "Regular", col=MUTED, alpha=g, anchor="mm")
            share = self.sr * (1 - u) + self.ss * u
            fr.text((float(x[3]), float(y[3]) - 10), f"{100 * share:.1f}%", 40, "Bold", col=col, alpha=ease(t, 3.0, 4.0) * hist_a, anchor="ms")
            ta = fade(t, 1.0, 2.0, tm - 0.2, tm + 0.4)
            fr.text((W / 2, 980), "random-gene set test, 2-4 genes: shuffled labels", 30, "Medium", col=INK, alpha=ta * hist_a, anchor="mm")
            tb = fade(t, tm + 1.0, tm + 1.8, t3, t3 + 0.6)
            fr.text((W / 2, 980), "donor-level score, 2-4 genes: shuffled labels", 30, "Medium", col=INK, alpha=tb * hist_a, anchor="mm")
        fr.text((W / 2, 92), "We test the tests", 44, "Bold", col=INK, alpha=fade(t, 0.5, 1.3, t3, t3 + 0.6), anchor="mm")
        fr.text((W / 2, 140), "labels shuffled: every alarm is a false alarm", 26, "Regular", col=MUTED,
                alpha=fade(t, 0.9, 1.7, t3, t3 + 0.6), anchor="mm")
        # method multiverse (line 3)
        if to_mv > 0:
            nm = len(self.methods)
            for k, mname in enumerate(self.methods):
                z = (k - (nm - 1) / 2) * 1.0
                g = ease_out(t, t3 + 0.6 + 0.3 * k, t3 + 1.4 + 0.3 * k)
                if g <= 0:
                    continue
                corners = np.array([[-1.5, -0.4, z], [1.5, -0.4, z], [1.5, 1.8, z], [-1.5, 1.8, z]])
                corners[:, :2] *= 0.6 + 0.4 * g
                x, y, _, _ = cam.project(corners)
                fr.polygon(list(zip(x, y)), hexrgb("#4FC3F7"), alpha=0.07 * g)
                fr.line3d(cam, corners, np.roll(corners, -1, 0), SKY if k else TEAL, 0.5 * g, 0.8)
                xl, yl, _, _ = cam.project(corners[3:4] + [[0, 0.12, 0]])
                fr.text((float(xl[0]), float(yl[0])), mname, 20, "SemiBold", col=TEAL if k == 0 else INK, alpha=g, anchor="lm")
                hit = ease_out(t, t3 + 3.2 + 0.35 * k, t3 + 3.8 + 0.35 * k)
                ang = np.linspace(0, 2 * np.pi, 60)
                ring = np.c_[0.32 * np.cos(ang), 0.7 + 0.32 * np.sin(ang), np.full(60, z)]
                fr.points3d(cam, ring, TEAL, 0.5 * hit, 0.02, max_r=4)
            # beam through the planes
            bg = ease(t, t3 + 2.8, t3 + 3.6)
            ph = (self.beam[:, 0] + t * 0.5) % 1
            zb = -3.6 + 7.2 * ph
            P = np.c_[0.05 * (self.beam[:, 1] - 0.5), 0.7 + 0.05 * (self.beam[:, 2] - 0.5), zb]
            fr.points3d(cam, P, TEAL, 0.5 * bg, 0.02, max_r=4)
            a = fade(t, t3 + 4.5, t3 + 5.5, D, D + 1)
            fr.text((W / 2, 980), "one claim, every method: does the verdict hold?", 30, "Medium", col=INK, alpha=a, anchor="mm")


# ===================================================================================================== 9 outputs
class Outputs(Scene):
    KC = {"claim": TEAL, "gene": VIOLET, "dataset": AMBER, "cell": CORAL, "region": SKY, "statement": INK,
          "paper": hexrgb("#FFE082"), "theme": PALE, "background": MUTED}

    def __init__(self, entry):
        super().__init__(entry)
        g = J("kg.json")
        self.P = np.array([n["xyz"] for n in g["nodes"]]) * 2.0
        self.kind = [n["kind"] for n in g["nodes"]]
        self.lab = [n["label"] for n in g["nodes"]]
        self.deg = np.array([n["deg"] for n in g["nodes"]], float)
        self.col = np.stack([self.KC.get(k, MUTED) for k in self.kind])
        self.E = np.array(g["edges"])
        self.order = np.argsort(np.linalg.norm(self.P, axis=1))
        rk = np.empty(len(self.P))
        rk[self.order] = np.arange(len(self.P))
        self.rank = rk / len(self.P)
        cand = [i for i, k in enumerate(self.kind) if k in ("cell", "region", "dataset")]
        self.show = sorted(cand, key=lambda i: -self.deg[i])[:7]

    def draw(self, fr, t):
        D = self.D
        c0 = Camera.orbit(-20 + 70 * ease(t, 0, D), 14 + 6 * np.sin(t * 0.2), 6.6 - 1.3 * ease(t, 0, D), fov=40)
        cam = Camera(c0.eye + c0.r * 1.25, c0.target + c0.r * 1.25, fov=40)
        E.dust(fr, cam, t)
        grow = ease(t, 0.3, 3.5)
        vis = ramp(grow * 1.15 - self.rank, 0, 0.15)
        P = self.P * (0.3 + 0.7 * ease_out(t, 0.2, 3.0))
        ev = np.minimum(vis[self.E[:, 0]], vis[self.E[:, 1]])
        keep = ev > 0.05
        if keep.any():
            a, b = P[self.E[keep, 0]], P[self.E[keep, 1]]
            c = (self.col[self.E[keep, 0]] + self.col[self.E[keep, 1]]) / 2
            fr.line3d(cam, a, b, c, 0.10 * ev[keep], 0.7, step=3.0)
        size = 0.02 + 0.012 * np.sqrt(self.deg)
        pulse = 1 + 0.25 * np.sin(t * 2.5 + np.arange(len(P)))
        fr.points3d(cam, P, self.col, 0.9 * vis * pulse, size, max_r=12)
        chips = [("Claim store", "every claim, test and rating", "a claim store"),
                 ("Knowledge graph", "claims, genes, cells, regions, datasets", "a knowledge graph"),
                 ("Atlas", "browse, search and compare", "a browsable atlas"),
                 ("MCP server", "AI assistants answer with cited evidence", "a server")]
        for k, (big, small, phrase) in enumerate(chips):
            ts = self.word(0, phrase) - 0.3
            a = fade(t, ts, ts + 0.6, D - 0.9, D - 0.2)
            dx = 30 * (1 - ease_out(t, ts, ts + 0.8))
            yb = 330 + 132 * k
            fr.scrim(1280, yb - 70, 1900, yb + 60, 0.55 * a, 40)
            fr.text((1340 + dx, yb), big, 40, "Bold", col=INK, alpha=a, anchor="ls")
            fr.text((1340 + dx, yb + 36), small, 24, "Regular", col=MUTED, alpha=a, anchor="ls")
            fr.line2d(1310 + dx, yb - 34, 1310 + dx, yb + 40, TEAL, 1.2 * a, 1.0)
        la = fade(t, 1.5, 2.5, D - 0.9, D - 0.2)
        for k, (kk, lab) in enumerate((("claim", "claims"), ("gene", "genes"), ("cell", "cell types"),
                                       ("region", "regions"), ("dataset", "datasets"))):
            x0 = 110 + 190 * k
            fr.splat([x0], [1010], self.KC[kk], 2.6 * la, 6)
            fr.text((x0 + 18, 1010), lab, 22, "Medium", col=MUTED, alpha=la, anchor="lm")
        fr.text((110, 960), "public release: CC BY 4.0 data, Apache-2.0 code", 22, "Regular", col=MUTED, alpha=la, anchor="lm")


# ===================================================================================================== 10 close
class Close(Scene):
    def __init__(self, entry):
        super().__init__(entry)
        z = nuclei()
        self.P = z["xyz"] * 1.4
        names = list(z["cls_names"])
        self.col = np.stack([CLASS_COLORS.get(names[c], MUTED) for c in z["cls"]])

    def draw(self, fr, t):
        D = self.D
        cam = Camera.orbit(30 + 25 * t / D, 12, 6.8 + 1.2 * t / D, target=(0, 0.6, 0))
        E.dust(fr, cam, t)
        fr.points3d(cam, self.P, self.col, 0.045, 0.003, max_r=3)
        parts = (("Every claim.", "Every claim"), ("Every dataset.", "Every dataset"), ("Donor by donor.", "Donor by donor"))
        f = E.font(64, "Bold")
        gap = 46
        widths = [f.getlength(s_) for s_, _ in parts]
        x = W / 2 - (sum(widths) + gap * 2) / 2
        fr.scrim(260, 420, 1660, 660, 0.55 * fade(t, 0.3, 1.0, D - 1.2, D - 0.3), 60)
        for k, (s_, phrase) in enumerate(parts):
            ts = self.word(0, phrase) - 0.15
            a = fade(t, ts, ts + 0.5, D - 1.2, D - 0.3)
            dy = 16 * (1 - ease_out(t, ts, ts + 0.7))
            fr.text((x, 500 + dy), s_, 64, "Bold", col=TEAL if k == 2 else INK, alpha=a, anchor="lm")
            x += widths[k] + gap
        ts = self.L[1]
        a = fade(t, ts, ts + 0.8, D - 1.2, D - 0.3)
        fr.text((W / 2, 600), "A living record of what single-cell studies of the brain agree on", 34, "Regular",
                col=INK, alpha=0.85 * a, anchor="mm")
        a = fade(t, ts + 1.0, ts + 1.8, D - 1.2, D - 0.3)
        fr.text((W / 2, 880), "github.com/sergiomarco25/pd-sc-claims", 26, "Medium", col=INK, alpha=a, anchor="mm")
        fr.text((W / 2, 920), "github.com/sergiomarco25/ad-sc-claims", 26, "Medium", col=INK, alpha=a, anchor="mm")


SCENE_CLASSES = {"opening": Opening, "need": Need, "donors": Donors, "claims": Claims, "harmonise": Harmonise,
                 "retest": Retest, "rating": Rating, "results": Results, "robustness": Robustness,
                 "outputs": Outputs, "close": Close}
CHAPTERS = {"need": "The need", "donors": "Donors, not nuclei", "claims": "Claims", "harmonise": "Harmonise",
            "retest": "Re-test everywhere", "rating": "Rate the evidence", "results": "What holds up",
            "robustness": "Test the tests", "outputs": "Open outputs"}
