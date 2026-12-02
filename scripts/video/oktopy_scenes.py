"""oktopy video, framework-first version: the purple octopus, the framework scenes and the framework drawing.
Imported by render.py after scenes.py; replaces and adds entries in scenes.SCENE_CLASSES and scenes.CHAPTERS."""
import json
import tomllib
from pathlib import Path

import numpy as np
from PIL import ImageDraw

import engine as E
import scenes as S
from engine import (AMBER, CORAL, FAINT, INK, MUTED, OUTCOME, PALE, SKY, SLATE, TEAL, VIOLET, H, W, Camera, ease,
                    ease_out, fade, hexrgb, ramp, smooth)
from scenes import J, Scene, VERDICT_COLORS, fmt

REPO = Path(__file__).resolve().parents[2]


def oktopy_methods_toml():
    """The method registry of the installed oktopy engine: this Python's, else the analysis environment's
    ($PDREP_PYTHON, or [envs] python in config/project.toml). The same lookup as deck.py."""
    import importlib.util
    import os
    import subprocess
    spec = importlib.util.find_spec("oktopy")
    if spec is not None:
        return Path(spec.origin).with_name("methods.toml")
    py = os.environ.get("PDREP_PYTHON") or tomllib.load(open(REPO / "config" / "project.toml", "rb"))["envs"]["python"]
    out = subprocess.run([os.path.expanduser(py), "-I", "-c", "import oktopy, os; print(os.path.dirname(oktopy.__file__))"],
                         capture_output=True, text=True, check=True)
    return Path(out.stdout.strip()) / "methods.toml"
U = W / 1920.0                       # layout unit: 1 at 1080p, 2 at 4K (the drawing)
PURPLE, LILAC, DEEP, SUCKER = hexrgb("#9B5CFF"), hexrgb("#D2B6FF"), hexrgb("#6A2BE0"), hexrgb("#FFD3F6")
GOLD = hexrgb("#FFC857")
PIECES = {  # name: (title, colour, tentacle index, world position of the card)
    "db": ("Claim database", TEAL, 3, np.array([-3.3, 1.25, 0.0])),
    "corpus": ("Data corpus", SKY, 4, np.array([-3.3, -1.35, 0.0])),
    "registry": ("Method registry", GOLD, 0, np.array([3.3, 1.25, 0.0])),
    "agent": ("AI agent", hexrgb("#FF7EB6"), 7, np.array([3.3, -1.35, 0.0])),
}
CARD_HALF = np.array([1.34, 0.79])


# ===================================================================================================== the octopus
class Octopus:
    """Procedural octopus of glowing particles: an egg-shaped mantle with two eyes and eight tapering tentacles
    with suckers. `points(t, targets, weights)` bends tentacle k towards targets[k] by weights[k] (0..1)."""

    def __init__(self, n=60000, seed=0):
        rng = np.random.default_rng(seed)
        self.n = n
        ne = 600
        nt = (n - int(n * 0.30) - ne) // 8
        nm = n - ne - 8 * nt          # the mantle takes the remainder, so there are exactly n points
        self.nm, self.ne, self.nt = nm, ne, nt
        self.m_th = np.arccos(1 - 2 * rng.random(nm) ** 1.0)
        self.m_ph = rng.random(nm) * 2 * np.pi
        self.m_r = rng.random(nm) ** 0.12
        self.e_side = np.where(np.arange(ne) < ne // 2, -1.0, 1.0)
        v = rng.standard_normal((ne, 3))
        self.e_off = v / np.linalg.norm(v, axis=1, keepdims=True) * (rng.random((ne, 1)) ** 0.5)
        self.t_s = rng.random((8, nt)) ** 1.15
        self.t_a = rng.random((8, nt)) * 2 * np.pi
        self.t_r = rng.random((8, nt)) ** 0.35
        under = np.cos(self.t_a - 1.5 * np.pi) > 0.55
        self.sucker = under & (((self.t_s * 34) % 1) < 0.28) & (self.t_s > 0.06)
        base_c = np.zeros((nm, 3), np.float32)
        top = (np.cos(self.m_th)[:, None] + 1) / 2
        base_c[:] = DEEP * (1 - top) + LILAC * top * 0.85 + PURPLE * 0.25
        spots = rng.random(nm) < 0.04
        base_c[spots] = LILAC
        self.m_col = base_c
        self.e_col = np.where((np.linalg.norm(self.e_off, axis=1) < 0.45)[:, None], hexrgb("#1A0B33"), hexrgb("#FFF4FF"))
        tc = DEEP[None, None] * (1 - self.t_s[..., None]) + LILAC[None, None] * self.t_s[..., None]
        tc = tc * 0.75 + PURPLE * 0.25
        tc[self.sucker] = SUCKER
        self.t_col = tc.reshape(-1, 3).astype(np.float32)

    @staticmethod
    def base(k):
        a = 2 * np.pi * k / 8 + np.pi / 8
        return a, np.array([0.30 * np.cos(a), -0.42, 0.30 * np.sin(a)])

    def centerline(self, k, s, t, target=None, w=0.0):
        a, b0 = self.base(k)
        r = 0.30 + 1.55 * s
        y = -0.42 - 1.0 * s + 0.9 * s ** 3
        phi = a + 0.34 * s * np.sin(1.05 * t + k * 0.9 - 2.6 * s)
        free = np.c_[r * np.cos(phi), y + 0.13 * s * np.sin(0.85 * t + k + 4 * s), r * np.sin(phi)]
        if target is None or w <= 0:
            return free
        tgt = np.asarray(target, float)
        out = np.array([np.cos(a), 0, np.sin(a)])
        b1 = b0 + out * 0.9 + np.array([0, -0.35, 0])
        b2 = tgt + (b0 - tgt) * 0.35 + np.array([0, -0.25, 0.15])
        ss = s[:, None]
        bez = (1 - ss) ** 3 * b0 + 3 * (1 - ss) ** 2 * ss * b1 + 3 * (1 - ss) * ss ** 2 * b2 + ss ** 3 * tgt
        bez[:, 1] += 0.06 * np.sin(1.6 * t + k + 7 * s) * s * (1 - s) * 4
        return free * (1 - w) + bez * w

    def points(self, t, center=(0, 0, 0), scale=1.0, targets=None, weights=None):
        center = np.asarray(center, float)
        br = 1 + 0.035 * np.sin(1.4 * t)
        th, ph = self.m_th, self.m_ph
        widen = 1 + 0.10 * np.cos(th)
        x = 0.62 * br * np.sin(th) * np.cos(ph) * widen
        z = 0.58 * br * np.sin(th) * np.sin(ph) * widen
        y = 0.88 * br * np.cos(th)
        y = np.where(y < 0, y * 0.55, y) + 0.32
        Pm = np.c_[x, y, z] * self.m_r[:, None]
        # tilt the mantle back a little and sway
        tilt = 0.28 + 0.05 * np.sin(0.7 * t)
        c, s_ = np.cos(tilt), np.sin(tilt)
        Pm = Pm @ np.array([[1, 0, 0], [0, c, s_], [0, -s_, c]]).T
        eyes = np.c_[0.25 * self.e_side, np.full(self.ne, 0.02), np.full(self.ne, 0.50)] + self.e_off * 0.075
        tent = []
        ds = 0.004
        for k in range(8):
            tg = None if targets is None else targets[k]
            w = 0.0 if weights is None else float(weights[k])
            sk = self.t_s[k]
            C = self.centerline(k, sk, t, tg, w)
            C2 = self.centerline(k, np.minimum(sk + ds, 1.0), t, tg, w)
            T = C2 - C
            T /= np.linalg.norm(T, axis=1, keepdims=True) + 1e-9
            ref = np.where(np.abs(T[:, 1:2]) > 0.9, np.array([[1.0, 0, 0]]), np.array([[0, 1.0, 0]]))
            N = np.cross(T, ref)
            N /= np.linalg.norm(N, axis=1, keepdims=True) + 1e-9
            B = np.cross(T, N)
            rad = (0.125 * (1 - 0.86 * sk) + 0.012)[:, None]
            off = (np.cos(self.t_a[k])[:, None] * N + np.sin(self.t_a[k])[:, None] * B) * rad * self.t_r[k][:, None]
            tent.append(C + off)
        P = np.concatenate([Pm, eyes] + tent) * scale + center
        col = np.concatenate([self.m_col, self.e_col, self.t_col])
        inten = np.concatenate([np.full(self.nm, 1.0), np.full(self.ne, 2.2), np.where(self.sucker.ravel(), 1.8, 1.0)])
        return P.astype(np.float32), col, inten.astype(np.float32)

    def tentacle_path(self, k, t, target, w, scale=1.0, center=(0, 0, 0), n=60):
        s = np.linspace(0, 1, n)
        return self.centerline(k, s, t, target, w) * scale + np.asarray(center, float)


# ===================================================================================================== card textures
def icon(d, kind, x, y, s, col):
    c = tuple(int(255 * v) for v in col) + (255,)
    if kind == "db":
        for i in range(3):
            yy = y + i * 20 * s
            d.ellipse([x, yy, x + 70 * s, yy + 22 * s], outline=c, width=int(4 * s))
        d.line([x, y + 11 * s, x, y + 51 * s], fill=c, width=int(4 * s))
        d.line([x + 70 * s, y + 11 * s, x + 70 * s, y + 51 * s], fill=c, width=int(4 * s))
    elif kind == "corpus":
        for i in range(4):
            for j in range(3):
                d.ellipse([x + i * 20 * s, y + j * 20 * s, x + i * 20 * s + 12 * s, y + j * 20 * s + 12 * s], fill=c)
    elif kind == "registry":
        for i in range(3):
            yy = y + i * 22 * s
            d.rounded_rectangle([x, yy, x + 14 * s, yy + 14 * s], radius=3 * s, outline=c, width=int(3 * s))
            d.line([x + 3 * s, yy + 7 * s, x + 7 * s, yy + 11 * s, x + 13 * s, yy + 2 * s], fill=c, width=int(3 * s))
            d.line([x + 24 * s, yy + 7 * s, x + 70 * s, yy + 7 * s], fill=c, width=int(4 * s))
    elif kind == "agent":
        d.rounded_rectangle([x, y, x + 70 * s, y + 46 * s], radius=12 * s, outline=c, width=int(4 * s))
        d.polygon([(x + 14 * s, y + 46 * s), (x + 30 * s, y + 46 * s), (x + 12 * s, y + 62 * s)], fill=c)
        for i in range(3):
            d.ellipse([x + (16 + 16 * i) * s, y + 19 * s, x + (24 + 16 * i) * s, y + 27 * s], fill=c)


PIECE_TEXT = {
    "db": ["581 claims from 26 papers", "tests, verdicts, certainty", "+ rated findings of new analyses"],
    "corpus": ["23 public datasets, 2 fields", "one schema, same cell classes", "donor x region x cell profiles"],
    "registry": ["best practices + benchmarks", "primary and alternative tests", "calibrated on shuffled labels"],
    "agent": ["reads papers, writes claims", "runs new donor-level analyses", "answers with cited evidence"],
}


def piece_tex(key, glow=0.0, scale=2):
    title, col, _, _ = PIECES[key]
    hexc = "#%02X%02X%02X" % tuple(int(255 * v) for v in col)
    im = E.rounded_tex(560, 330, border=hexc, border_alpha=0.55 + 0.45 * glow, scale=scale)
    d = ImageDraw.Draw(im)
    s = scale
    icon(d, key, 36 * s, 36 * s, s, col)
    d.text((132 * s, 40 * s), title, font=E.font(36 * s, "Bold"), fill=(238, 242, 248))
    for i, ln in enumerate(PIECE_TEXT[key]):
        y = (128 + 52 * i) * s
        d.ellipse([38 * s, y + 9 * s, 50 * s, y + 21 * s], fill=tuple(int(255 * v) for v in col) + (255,))
        d.text((66 * s, y), ln, font=E.font(25 * s, "Regular", "Text"), fill=(200, 208, 222))
    return im


# ===================================================================================================== 0 opening
class OpeningOk(Scene):
    def __init__(self, entry):
        super().__init__(entry)
        z = S.nuclei()
        self.Pn = z["xyz"] * 1.7
        names = list(z["cls_names"])
        self.cn = np.stack([S.CLASS_COLORS.get(names[c], MUTED) for c in z["cls"]])
        n = len(self.Pn)
        self.oct = Octopus(n=n, seed=1)
        rng = np.random.default_rng(1)
        v = rng.standard_normal((n, 3))
        v /= np.linalg.norm(v, axis=1, keepdims=True)
        self.P0 = v * rng.uniform(9, 22, (n, 1))
        self.delay = rng.uniform(0, 1.8, n)
        P1, _, _ = self.oct.points(0.0)
        # morph nuclei to octopus points of similar height
        self.map = np.empty(n, int)
        on = np.argsort(self.Pn[:, 1])
        oo = np.argsort(P1[:, 1])
        self.map[on] = oo
        self.m_delay = rng.uniform(0, 1.4, n)

    def draw(self, fr, t):
        D = self.D
        t2 = self.L[2]
        u = ease(t - self.delay, 0.3, 4.6)[:, None]
        Pn = self.P0 * (1 - u) + self.Pn * u
        tm = self.L[1] + 1.5
        m = ease(t - self.m_delay, tm, tm + 3.6)[:, None]
        Po, co, io = self.oct.points(t, center=(0, 0.35, 0), scale=1.35)
        Po, co, io = Po[self.map], co[self.map], io[self.map]
        P = Pn * (1 - m) + Po * m
        col = self.cn * (1 - m) + co * m
        inten = (0.09 + 0.10 * (1 - u[:, 0])) * (1 - m[:, 0]) + 0.075 * io * m[:, 0]
        az = -60 + 70 * ease(t, 0, tm + 3) + 12 * np.sin(t * 0.25)
        cam = Camera.orbit(az, 6 + 6 * ease(t, 0, D), 10.5 - 3.4 * ease(t, 0, tm + 2), target=(0, 0.2 - 0.55 * ease(t, t2 - 1, t2 + 1), 0))
        E.dust(fr, cam, t, inten=0.12)
        fr.points3d(cam, P, col, inten, 0.0032, max_r=4)
        a = fade(t, t2 - 0.2, t2 + 1.2, D - 1.2, D - 0.3)
        track = 6 + 40 * (1 - ease_out(t, t2 - 0.2, t2 + 2.2))
        fr.scrim(420, 760, 1500, 1040, 0.5 * a, 60)
        fr.text((W / 2, 850), "oktopy", 132, "Black", col=LILAC, alpha=a, anchor="mm", tracking=track)
        a2 = fade(t, t2 + 0.9, t2 + 2.0, D - 1.2, D - 0.3)
        fr.text((W / 2, 935), "published claims  →  living, testable evidence", 38, "Light", col=INK, alpha=a2, anchor="mm")
        a3 = fade(t, t2 + 1.6, t2 + 2.7, D - 1.2, D - 0.3)
        fr.text((W / 2, 995), "A FRAMEWORK  ·  APPLIED TO PARKINSON'S AND ALZHEIMER'S DISEASE", 20, "SemiBold", col=TEAL,
                alpha=a3, anchor="mm", tracking=6)


# ===================================================================================================== need (both fields)
class NeedOk(S.Need):
    def __init__(self, entry):
        Scene.__init__(self, entry)
        pd_papers = J("papers.json")
        ad = J("ad.json")
        facts = J("facts.json")
        dsinfo = {d["dataset"]: d for d in facts["pd"]["dataset_table"]}
        dsinfo.update({d["dataset"]: d for d in ad["datasets"]})
        papers = [p for pair in zip(pd_papers[:16], ad["papers"] * 2) for p in pair][:22]
        self.tex, self.n = [], len(papers)
        for p in papers:
            d = dsinfo.get(p["paper_id"])
            reg = str(d["regions"]).split(";") if d else []
            self.tex.append(S.paper_tex(p, d["n_donors"] if d else None,
                                        (reg[0] if len(reg) == 1 else f"{len(reg)} regions") if d else ""))
        donors = np.array([d["n_donors"] for d in facts["pd"]["dataset_table"]] + [d["n_donors"] for d in ad["datasets"]])
        self.median_donors = float(np.median(donors))
        nreg = np.array([len(str(d["regions"]).split(";")) for d in facts["pd"]["dataset_table"]] +
                        [len(str(d["regions"]).split(";")) for d in ad["datasets"]])
        self.one_two = int((nreg <= 2).sum())
        self.nds = len(donors)
        rng = np.random.default_rng(4)
        self.phase = rng.uniform(0, 1, (self.n, 40))
        self.jit = rng.standard_normal((self.n, 40, 3)) * 0.12
        self.kind = rng.choice([TEAL, AMBER, CORAL, PALE], (self.n, 40), p=[0.4, 0.3, 0.1, 0.2])
        self.up, self.down = S.claim_glyph(True, "Study A"), S.claim_glyph(False, "Study B")


# ===================================================================================================== framework
class Framework(Scene):
    """The octopus with the four pieces; each piece is reached by one tentacle as the narration names it."""

    def __init__(self, entry, oct_n=36000):
        super().__init__(entry)
        self.oct = Octopus(n=oct_n, seed=2)
        self.tex = {k: [piece_tex(k, g) for g in (0.0, 1.0)] for k in PIECES}
        rng = np.random.default_rng(6)
        self.pk = rng.random((4, 30))

    def piece_time(self, i):
        return self.L[i + 1] if len(self.L) > i + 1 else 0.0

    def scene(self, fr, t, cam, reach, glow, appear, pulses=None):
        targets, weights = [None] * 8, np.zeros(8)
        for i, (key, (title, col, k, pos)) in enumerate(PIECES.items()):
            edge = pos + np.array([CARD_HALF[0] * (1 if pos[0] < 0 else -1) * 0.92, -0.15, 0.05])
            targets[k], weights[k] = edge, reach[i]
        P, col, inten = self.oct.points(t, center=(0, 0.05, 0), scale=1.0, targets=targets, weights=weights)
        fr.points3d(cam, P, col, 0.085 * inten, 0.0045, max_r=5)
        for i, (key, (title, colr, k, pos)) in enumerate(PIECES.items()):
            if appear[i] <= 0.01:
                continue
            g = glow[i]
            sc = 0.82 + 0.18 * appear[i] + 0.05 * g
            tex = self.tex[key][1 if g > 0.5 else 0]
            fr.card(cam, tex, pos, np.array([CARD_HALF[0] * sc, 0, 0]), np.array([0, CARD_HALF[1] * sc, 0]), alpha=appear[i])
            if g > 0.01:
                ring = np.c_[pos[0] + 1.25 * np.cos(np.linspace(0, 2 * np.pi, 90)),
                             pos[1] + 0.78 * np.sin(np.linspace(0, 2 * np.pi, 90)), np.full(90, pos[2] - 0.05)]
                fr.points3d(cam, ring, colr, 0.25 * g, 0.012, max_r=3)
            # data flowing along the tentacle into the body
            if reach[i] > 0.6 and (pulses is None or pulses[i]):
                edge = targets[k]
                path = self.oct.tentacle_path(k, t, edge, weights[k], center=(0, 0.05, 0))
                ph = (self.pk[i] + t * 0.45) % 1.0
                idx = ((1 - ph) * (len(path) - 1)).astype(int)
                fr.points3d(cam, path[idx], colr, 0.9 * reach[i] * np.sin(np.pi * ph), 0.03, max_r=6)

    def draw(self, fr, t):
        D = self.D
        cam = Camera.orbit(10 * np.sin(t * 0.18), 7, 9.0 - 0.4 * ease(t, 0, D), target=(0, -0.05, 0), fov=40)
        E.dust(fr, cam, t)
        reach = [ease(t, self.piece_time(i) - 0.4, self.piece_time(i) + 1.6) for i in range(4)]
        appear = [ease(t, self.piece_time(i) - 0.6, self.piece_time(i) + 0.6) for i in range(4)]
        glow = [fade(t, self.piece_time(i), self.piece_time(i) + 0.6,
                     (self.Le[i + 1] if len(self.Le) > i + 1 else D) - 0.2, (self.Le[i + 1] if len(self.Le) > i + 1 else D) + 0.6)
                for i in range(4)]
        self.scene(fr, t, cam, reach, glow, appear)
        a = fade(t, 0.4, 1.4, D - 1, D)
        fr.text((W / 2, 1010), "oktopy", 30, "Black", col=LILAC, alpha=a, anchor="mm", tracking=4)


# ===================================================================================================== registry
def hist_bars(fr, cam, dens, col, t0, t, inten=1.0, zoff=0.0, xoff=0.0):
    nb = len(dens)
    for i, d in enumerate(dens):
        g = ease_out(t, t0 + 0.05 * i, t0 + 0.05 * i + 0.9)
        if g <= 0.01:
            continue
        x = (i - (nb - 1) / 2) * 0.32 + xoff
        h = 0.9 * d * g
        n = max(3, int(h / 0.035))
        for dx in (-0.08, 0, 0.08):
            for dz in (-0.08, 0, 0.08):
                P = np.c_[np.full(n, x + dx), np.linspace(0, h, n), np.full(n, zoff + dz)]
                fr.points3d(cam, P, col, 0.06 * inten, 0.012, max_r=3)
        fr.points3d(cam, np.array([[x, h, zoff]]), col, 0.9 * inten * g, 0.05, max_r=10)


TIER_COL = {"primary": TEAL, "sensitivity": SKY, "exploratory": VIOLET, "excluded": CORAL}
TIERS = list(TIER_COL)
ROWS = [("de.case_control", "Expression change, case vs control"), ("de.continuous", "Change along a disease stage"),
        ("geneset.small", "Two to four named genes"), ("geneset.shift", "A gene programme shifts"),
        ("composition.case_control", "A cell type gains or loses share"), ("state.existence", "A distinct cell state exists"),
        ("trajectory", "Order along a trajectory"), ("spatial.neighbourhood", "Cell types sit together (spatial)"),
        ("atac.da", "Chromatin accessibility (ATAC)"), ("proteomics.da", "Protein abundance (proteomics)")]
FOCUS_ROWS = {"de.case_control", "geneset.shift", "composition.case_control"}
LABEL = {"edger_ql": "edgeR QL", "deseq2": "DESeq2", "limma_voom": "limma-voom", "dreamlet": "dreamlet", "nebula": "NEBULA",
         "wilcoxon_pseudobulk": "Wilcoxon", "cell_level_tests": "cell-level tests", "edger_ql_stage": "edgeR QL",
         "spearman_pseudobulk": "Spearman", "donor_score": "donor score", "random_set_competitive": "random gene sets",
         "camera": "camera", "single_gene_fdr": "single genes", "donor_score_adjusted": "adjusted score",
         "decoupler_ulm": "decoupler", "second_resource": "2nd resource", "cell_scores_per_donor": "cell scores",
         "clr_mwu": "CLR test", "sccoda": "scCODA", "propeller": "propeller", "sccomp": "sccomp", "milo": "Milo",
         "cell_count_tests": "cell counts", "state_coherence": "co-expression", "leiden_resolutions": "Leiden",
         "trajectory_gene_proxy": "gene proxy", "lamian": "Lamian", "squidpy_nhood_per_donor": "Squidpy / donor",
         "squidpy_co_occurrence": "co-occurrence", "pooled_sections": "pooled sections",
         "atac_pseudobulk_edger": "pseudobulk edgeR", "chromvar_per_donor": "chromVAR", "limma_proteomics": "limma",
         "deqms": "DEqMS"}
COLX = [560, 860, 1160, 1460]   # tier column starts in the row texture (1080p units, x2 in the texture)


def row_tex(title, methods, highlight=False, flash=0.0, header=False):
    w, h, s = 1760, 104, 2
    im = E.rounded_tex(w, h, fill="#0B1528", alpha=0.88, border="#2EE6C9" if highlight else "#3A4560",
                       border_alpha=0.9 if highlight else 0.6, radius=18, scale=s)
    d = ImageDraw.Draw(im)
    if header:
        d.text((28 * s, h * s // 2), "ANALYSIS TASK", font=E.font(20 * s, "Bold"), fill=(140, 151, 173), anchor="lm")
        for x, tier in zip(COLX, TIERS):
            c = tuple(int(255 * v) for v in TIER_COL[tier])
            d.ellipse([x * s, (h // 2 - 8) * s, (x + 16) * s, (h // 2 + 8) * s], fill=c)
            d.text(((x + 28) * s, h * s // 2), tier.upper(), font=E.font(20 * s, "Bold"), fill=c, anchor="lm")
        return im
    d.text((28 * s, h * s // 2), title, font=E.font(25 * s, "SemiBold"), fill=(238, 242, 248), anchor="lm")
    for x, tier in zip(COLX, TIERS):
        ms = [m for m in methods if m["tier"] == tier]
        cx = x
        for m in ms:
            lab = LABEL.get(m["id"], m["id"].replace("_", " "))
            f = E.font(19 * s, "SemiBold")
            tw = f.getlength(lab) / s + 26
            if cx + tw > x + 292:
                d.text((cx * s, h * s // 2), f"+{len(ms) - ms.index(m)}", font=E.font(19 * s, "Bold"), fill=(140, 151, 173), anchor="lm")
                break
            col = TIER_COL[tier]
            c = tuple(int(255 * v) for v in col)
            hi = highlight and tier == "primary"
            fill = c + (int(255 * (0.85 if hi else (0.30 + 0.5 * flash))),) if m["status"] == "implemented" else (0, 0, 0, 0)
            d.rounded_rectangle([cx * s, 30 * s, (cx + tw) * s, 74 * s], radius=12 * s, fill=fill,
                                outline=c + (255,), width=(4 if hi else 2) * s // 2 * 2)
            d.text(((cx + tw / 2) * s, 52 * s), lab, font=f, fill=(10, 14, 26) if hi else (238, 242, 248), anchor="mm")
            cx += tw + 10
    return im


class Registry(Scene):
    def __init__(self, entry):
        super().__init__(entry)
        reg = tomllib.load(open(oktopy_methods_toml(), "rb"))
        self.version = reg.get("version", "")
        self.n_tasks = len(reg["task"])
        self.n_methods = sum(len(t_["method"]) for t_ in reg["task"].values())
        self.rows = [(name, title, reg["task"][name]["method"]) for name, title in ROWS if name in reg["task"]]
        self.tex = {}
        c = J("calibration.json")
        hr, hs = np.array(c["random"]["hist"], float), np.array(c["score"]["hist"], float)
        self.dr, self.ds = hr / hr.mean(), hs / hs.mean()
        self.sr, self.ss = c["random"]["share05"], c["score"]["share05"]
        self.header = row_tex("", [], header=True)

    def rtex(self, i, highlight, flash):
        key = (i, highlight, round(flash, 1))
        if key not in self.tex:
            name, title, methods = self.rows[i]
            self.tex[key] = row_tex(title, methods, highlight, flash)
        return self.tex[key]

    def draw(self, fr, t):
        D = self.D
        t1, t2, t3 = self.L[1], self.L[2], self.L[3]
        hist = fade(t, t2 + 0.3, t2 + 1.6, t3 - 0.4, t3 + 0.8)
        tab = 1 - hist
        cam = Camera.orbit(-12 + 6 * np.sin(t * 0.12), 9, 10.2 - 0.6 * ease(t, 0, t2), target=(0, -0.45, 0), fov=40)
        E.dust(fr, cam, t)
        n = len(self.rows)
        ys = np.linspace(2.0, -3.0, n + 1)
        sweep = (t - t3 - 2.2) / 3.0
        if tab > 0.01:
            fr.text((W / 2, 96), "ranked by:  single-cell best practices  ·  independent benchmarks  ·  calibration", 24,
                    "SemiBold", col=GOLD, alpha=ease(t, 0.6, 1.6) * tab, anchor="mm")
            fr.text((W - 96, 1040), f"registry {self.version}:  {self.n_tasks} tasks, {self.n_methods} methods  ·  "
                    "filled = implemented, outline = planned", 20, "Medium", col=MUTED, alpha=ease(t, 1, 2) * tab, anchor="rs")
            hz = 0.0
            a = ease(t, 0.3, 1.2) * tab
            fr.card(cam, self.header, np.array([0, ys[0], hz]), np.array([4.6, 0, 0]), np.array([0, 0.27, 0]), alpha=a)
            for i in range(n):
                ti = 0.6 + 0.25 * i
                g = ease_out(t, ti, ti + 1.0)
                if g <= 0.01:
                    continue
                name = self.rows[i][0]
                foc = t1 - 0.3 < t < t2 + 0.4
                hl = foc and name in FOCUS_ROWS
                flash = float(np.exp(-((sweep - i / n) ** 2) / 0.004)) if 0 < sweep < 1.3 else 0.0
                z = -6 * (1 - g)
                alpha = g * tab * (0.45 if foc and not hl else 1.0)
                fr.card(cam, self.rtex(i, hl, flash), np.array([0, ys[i + 1], z]), np.array([4.6, 0, 0]),
                        np.array([0, 0.27, 0]), alpha=alpha)
            if 0 < sweep < 1.3:
                y = 2.0 - 5.0 * sweep
                fr.line3d(cam, [[-4.8, y, 0.05]], [[4.8, y, 0.05]], GOLD, 1.0 * tab, 1.0)
        # calibration
        if hist > 0.01:
            hcam = Camera.orbit(-20, 16, 7.4, target=(0, 0.7, 0), fov=40)
            tm = self.word(2, "so it was replaced") - 0.3
            u = ease(t, tm, tm + 1.8)
            dens = self.dr * (1 - u) + self.ds * u
            colh = CORAL * (1 - u) + TEAL * u
            hist_bars(fr, hcam, dens, colh, t2 + 0.5, t, inten=hist)
            fr.line3d(hcam, [[-3.4, 0.9, 0]], [[3.4, 0.9, 0]], INK, 0.45 * hist, 0.8)
            x, y, _, _ = hcam.project(np.array([[3.5, 0.9, 0], [-3.04, 0.9 * dens[0] + 0.2, 0]]))
            fr.text((float(x[0]) + 10, float(y[0])), "expected with no real difference", 22, "Medium", col=MUTED, alpha=hist, anchor="lm")
            share = self.sr * (1 - u) + self.ss * u
            fr.text((float(x[1]), float(y[1]) - 10), f"{100 * share:.1f}%", 44, "Bold", col=colh, alpha=hist, anchor="ms")
            fr.text((W / 2, 92), "Every test is tested", 44, "Bold", col=INK, alpha=hist, anchor="mm")
            fr.text((W / 2, 140), "case and control labels shuffled: every alarm is a false alarm", 26, "Regular", col=MUTED,
                    alpha=hist, anchor="mm")
            lab = "random-gene set test, 2-4 genes" if u < 0.5 else "donor score, 2-4 genes"
            fr.text((W / 2, 980), lab, 30, "Medium", col=INK, alpha=hist, anchor="mm")
        av = fade(t, t3 + 0.6, t3 + 1.4, D - 0.6, D + 0.4)
        if av > 0.01:
            fr.scrim(560, 880, 1360, 1060, 0.7 * av, 50)
            sw = ease(t, t3 + 1.4, t3 + 2.0)
            fr.text((W / 2, 935), f"registry  0.2.0  →  {self.version}" if sw > 0.5 else "registry  0.2.0", 40, "Bold",
                    col=GOLD, alpha=av, anchor="mm")
            fr.text((W / 2, 990), "re-test every claim  ·  diff the verdicts  ·  explain each change", 28, "Regular",
                    col=INK, alpha=ease(t, t3 + 2.6, t3 + 3.4) * av, anchor="mm")


# ===================================================================================================== living evidence
LIVING_BEFORE = {"Supported": 62, "Supported (no effect)": 1, "Partly supported": 2, "Inconclusive": 57, "No effect": 0,
                 "Contradicted": 1, "Untested": 81}
LIVING_MOVES = [("Supported", "Inconclusive", 13), ("Inconclusive", "Supported", 6), ("Inconclusive", "No effect", 3),
                ("Inconclusive", "Contradicted", 1), ("Partly supported", "Inconclusive", 1),
                ("Untested", "Inconclusive", 1), ("Contradicted", "Untested", 1)]
HIGH_AFTER = {"Supported": 11, "Supported (no effect)": 1, "Inconclusive": 5, "No effect": 1}


class Living(Scene):
    def __init__(self, entry):
        super().__init__(entry)
        before = []
        for v, n in LIVING_BEFORE.items():
            before += [v] * n
        before = np.array(before, dtype=object)
        after = before.copy()
        for a, b, n in LIVING_MOVES:
            idx = np.where((before == a) & (after == a))[0][:n]
            after[idx] = b
        self.before, self.after = before, after
        self.moved = before != after
        self.n = len(before)
        order = S.VERDICT_ORDER
        self.slot0 = self.slots(before, order)
        self.slot1 = self.slots(after, order)
        high = np.zeros(self.n, bool)
        for v, n in HIGH_AFTER.items():
            idx = np.where((after == v) & ~self.moved)[0]
            idx = np.concatenate([np.where((after == v) & self.moved)[0], idx])[:n]
            high[idx] = True
        self.high = high
        rng = np.random.default_rng(5)
        self.ball = rng.standard_normal((self.n, 30, 3)) * 0.05
        self.order = np.argsort(rng.random(self.n))
        self.blobs = []
        names = [("SEA-AD", 84), ("PsychAD", 634), ("Leng 2021", 10), ("Lau 2020", 21), ("Sun 2023", 424)]
        for k, (nm, dn) in enumerate(names):
            m = int(400 + 900 * np.sqrt(dn / 634))
            v = rng.standard_normal((m, 3))
            v /= np.linalg.norm(v, axis=1, keepdims=True)
            self.blobs.append((nm, dn, v * (0.30 * rng.random((m, 1)) ** 0.33), S.hsv(0.08 + 0.17 * k, 0.5, 1.0)))

    @staticmethod
    def slots(v, order):
        tot = len(v)
        ang = np.zeros(tot)
        a0 = 0.0
        for k in order:
            idx = np.where(v == k)[0]
            span = 2 * np.pi * len(idx) / tot
            if len(idx):
                ang[idx] = a0 + (np.arange(len(idx)) + 0.5) / len(idx) * span
            a0 += span
        r = 1.75 + 0.22 * (np.arange(tot) % 3)
        return np.c_[np.cos(ang) * r, np.zeros(tot), np.sin(ang) * r]

    def draw(self, fr, t):
        D = self.D
        t1, t2 = self.L[1], self.L[2]
        cam = Camera.orbit(8 * np.sin(t * 0.15), 30, 9.0, target=(0, 0.3, 0), fov=40)
        E.dust(fr, cam, t)
        # corpus: two datasets, then three join (line 0 into line 1)
        tj = t1 - 2.5
        for k, (nm, dn, B, hue) in enumerate(self.blobs):
            joined = 1.0 if k < 2 else ease(t, tj + 0.5 * (k - 2), tj + 1.6 + 0.5 * (k - 2))
            if k >= 2 and joined <= 0:
                continue
            home = np.array([(k - 2) * 1.25, 2.55, -0.6])
            start = home + np.array([6, 2.5, -4])
            c = start * (1 - joined) + home * joined
            fr.points3d(cam, c + B * (1 + 0.04 * np.sin(t * 2 + k)), hue, 0.14 * ease(t, 0.3, 1.2), 0.008, max_r=4)
            x, y, _, _ = cam.project(c[None] + [[0, -0.45, 0]])
            fr.text((float(x[0]), float(y[0])), nm, 20, "SemiBold", col=INK if k < 2 else AMBER, alpha=ease(t, 0.5, 1.3) * max(joined, 0), anchor="mm")
        lab = "2 datasets" if t < tj + 2.5 else "5 datasets"
        fr.text((W - 96, 150), lab, 52, "Bold", col=AMBER if lab[0] == "5" else INK, alpha=ease(t, 0.5, 1.3), anchor="rs")
        fr.text((W - 96, 190), "Alzheimer's disease corpus, 204 claims", 24, "Regular", col=MUTED, alpha=ease(t, 0.5, 1.3), anchor="rs")
        # verdict ring: each claim one cluster; moved claims fly to their new verdict
        tm = t1 + 0.6
        rank = np.cumsum(self.moved) - 1
        mv = np.array([ease(t, tm + 0.16 * rank[i], tm + 1.8 + 0.16 * rank[i]) if self.moved[i] else 0.0 for i in range(self.n)])

        def at(m):
            p_ = self.slot0 * (1 - m[:, None]) + self.slot1 * m[:, None]
            p_[:, 1] += 1.1 * np.sin(np.pi * m)
            return p_
        pos = at(mv)
        for lag in (0.04, 0.08, 0.12, 0.16, 0.2):
            ml = np.clip(mv - lag, 0, 1)
            fl = self.moved & (mv > lag) & (mv < 1)
            if fl.any():
                fr.points3d(cam, at(ml)[fl], np.stack([VERDICT_COLORS[v] for v in self.after[fl]]), 0.5 * (1 - lag * 4), 0.03, max_r=5)
        c0 = np.stack([VERDICT_COLORS[v] for v in self.before])
        c1 = np.stack([VERDICT_COLORS[v] for v in self.after])
        col = c0 * (1 - mv[:, None]) + c1 * mv[:, None]
        hi = ease(t, self.word(1, "eighteen") - 0.2, self.word(1, "eighteen") + 1.0) * self.high
        P = (pos[:, None, :] + self.ball).reshape(-1, 3)
        C = np.repeat(col, 30, 0)
        I = np.repeat(0.14 + 0.35 * self.moved * np.sin(np.pi * mv) + 0.25 * hi, 30) * ease(t, 0.4, 1.4)
        fr.points3d(cam, P, C, I, 0.014, max_r=4)
        # verdict labels with live counts
        for v in ("Supported", "Inconclusive", "Untested", "No effect"):
            cur = int(round(((self.before == v) * (1 - (self.moved & (self.before == v)) * mv)).sum()
                            + ((self.after == v) & self.moved & (self.before != v)) @ mv))
            sel = self.after == v
            if not sel.any():
                continue
            ang = np.arctan2(self.slot1[sel, 2], self.slot1[sel, 0])
            am = np.arctan2(np.sin(ang).mean(), np.cos(ang).mean())
            pp = np.array([[np.cos(am) * 2.75, 0, np.sin(am) * 2.75]])
            x, y, _, _ = cam.project(pp)
            la = ease(t, 0.6, 1.4) * (1.0 if v != "No effect" else ease(t, tm, tm + 2))
            fr.text((float(x[0]), float(y[0])), f"{v.lower()}  {cur}", 26, "SemiBold", col=VERDICT_COLORS[v], alpha=la, anchor="mm")
        if hi.any():
            ang = np.linspace(0, 2 * np.pi, 16)
            ringp = (pos[self.high][:, None, :] + np.stack([0.12 * np.cos(ang), 0.12 * np.sin(ang) * 0, 0.12 * np.sin(ang)], -1)[None]).reshape(-1, 3)
            fr.points3d(cam, ringp, INK, 0.35 * hi.max(), 0.008, max_r=3)
        # counters
        for k, (big, small, phrase, colr) in enumerate((("26", "claims changed verdict", "twenty-six", INK),
                                                        ("13 → 6", "supported → inconclusive, and back", "thirteen", AMBER),
                                                        ("18", "reached high certainty", "eighteen", TEAL))):
            ts = self.word(1, phrase) - 0.2
            a = fade(t, ts, ts + 0.6, t2 + 1.0, t2 + 1.8)
            fr.text((110, 760 + 92 * k), big, 56, "Bold", col=colr, alpha=a, anchor="ls")
            fr.text((110 + 30 + E.font(56, "Bold").getlength(big), 760 + 92 * k), small, 26, "Regular", col=MUTED, alpha=a, anchor="ls")
        # line 3: one new idea, every dataset at once
        a = fade(t, t2 + 0.2, t2 + 1.0, D, D + 1)
        if a > 0.01:
            src = np.array([0.0, 4.2, 0.4])
            for k in range(5):
                home = np.array([(k - 2) * 1.25, 2.55, -0.6])
                ph = ((t - t2) * 0.9 + k * 0.13) % 1.0
                P = src + (home - src) * np.linspace(0, 1, 40)[:, None]
                fr.points3d(cam, P, LILAC, 0.25 * a, 0.012, max_r=3)
                fr.points3d(cam, (src + (home - src) * ph)[None], LILAC, 1.4 * a, 0.05, max_r=8)
            x, y, _, _ = cam.project(src[None])
            fr.text((float(x[0]), float(y[0]) - 20), "a new question", 30, "Bold", col=LILAC, alpha=a, anchor="ms")
            fr.text((W / 2, 1010), "tested in every dataset, at once", 30, "Medium", col=INK, alpha=a, anchor="mm")


# ===================================================================================================== question
def bubble(fr, x, y, text, alpha, side="l", col=INK, border=(155, 92, 255), width=640, size=30):
    if alpha <= 0.01:
        return
    f = E.font(size, "Medium", "Text")
    words, lines, cur = text.split(), [], ""
    for w_ in words:
        if f.getlength(cur + " " + w_) > width - 60 and cur:
            lines.append(cur)
            cur = w_
        else:
            cur = (cur + " " + w_).strip()
    lines.append(cur)
    h = 40 + len(lines) * (size + 12)
    x0 = x if side == "l" else x - width
    d = ImageDraw.Draw(fr.type)
    d.rounded_rectangle([x0, y, x0 + width, y + h], radius=22, fill=(12, 18, 34, int(225 * alpha)),
                        outline=border + (int(255 * alpha),), width=3)
    for i, ln in enumerate(lines):
        fr.text((x0 + 30, y + 26 + i * (size + 12)), ln, size, "Medium", family="Text", col=col, alpha=alpha, anchor="la",
                shadow=False)
    return h


class Question(Framework):
    def __init__(self, entry):
        super().__init__(entry)

    def packet(self, fr, a, b, t0, t, col, dur=1.0):
        u = ramp(t, t0, t0 + dur)
        if u <= 0 or u >= 1:
            return
        k = smooth(u)
        mid = (a + b) / 2 + np.array([0, -90])
        p = (1 - k) ** 2 * a + 2 * (1 - k) * k * mid + k ** 2 * b
        tr = np.linspace(max(0, k - 0.12), k, 14)
        q = ((1 - tr) ** 2)[:, None] * a + (2 * (1 - tr) * tr)[:, None] * mid + (tr ** 2)[:, None] * b
        fr.splat(q[:, 0], q[:, 1], col, np.linspace(0.2, 1.6, 14), np.linspace(2, 7, 14))
        fr.splat([p[0]], [p[1]], INK, 2.5, 5)

    def draw(self, fr, t):
        D = self.D
        t1, t2 = self.L[1], self.L[2]
        c0 = Camera.orbit(4 * np.sin(t * 0.15), 7, 11.8, target=(0, -0.05, 0), fov=40)
        cam = Camera(c0.eye + c0.r * 2.3, c0.target + c0.r * 2.3, fov=40)
        E.dust(fr, cam, t)
        one = [1.0] * 4
        glow = [0.0] * 4
        scr = {}
        for i, (key, (_, _, _, pos)) in enumerate(PIECES.items()):
            x, y, _, _ = cam.project(pos[None])
            scr[key] = np.array([float(x[0]), float(y[0])])
        x, y, _, _ = cam.project(np.array([[0, 0.3, 0]]))
        scr["engine"] = np.array([float(x[0]), float(y[0])])
        user = np.array([1565.0, 960.0])
        pa = ease(t, 0.3, 1.2)
        d = ImageDraw.Draw(fr.type)
        d.rounded_rectangle([1262, 110, 1868, 1040], radius=26, fill=(8, 12, 24, int(150 * pa)),
                            outline=(155, 92, 255, int(140 * pa)), width=2)
        fr.text((1290, 150), "ASK OKTOPY", 20, "Bold", col=LILAC, alpha=pa, anchor="lm", tracking=5)
        scr["user"] = user
        # timeline of events
        q1 = self.L[0] + 1.6
        ev = {"q1_up": (q1, "user", "agent"), "q1_db": (t1 + 0.1, "agent", "db"), "q1_back": (t1 + 2.6, "db", "agent"),
              "q1_ans": (t1 + 3.8, "agent", "user")}
        q2 = t2 + 0.2
        tt = [q2 + 0.8, q2 + 2.2, q2 + 4.6, q2 + 6.4, q2 + 8.2, q2 + 10.2, q2 + 11.6]
        ev.update({"q2_up": (tt[0], "user", "agent"), "q2_db": (tt[1], "agent", "db"), "q2_reg": (tt[2], "agent", "registry"),
                   "q2_eng": (tt[3], "registry", "engine"), "q2_corpus": (tt[4], "engine", "corpus"),
                   "q2_store": (tt[5], "engine", "db"), "q2_ans": (tt[6], "db", "agent")})
        busy = {k: 0.0 for k in PIECES}
        for name, (t0, a, b) in ev.items():
            if b in busy:
                busy[b] = max(busy[b], fade(t, t0 + 0.8, t0 + 1.1, t0 + 2.0, t0 + 2.6))
        glow = [busy[k] for k in PIECES]
        pulses = [busy[k] > 0.2 for k in PIECES]
        self.scene(fr, t, cam, one, glow, one, pulses=pulses)
        for name, (t0, a, b) in ev.items():
            col = LILAC if name.startswith("q2") else hexrgb("#FF7EB6")
            self.packet(fr, scr[a], scr[b], t0, t, col)
        # the user
        ua = ease(t, 0.4, 1.2)
        fr.splat([user[0]], [user[1] - 44], INK, 1.6 * ua, 12)
        fr.line2d(user[0] - 34, user[1] + 6, user[0] + 34, user[1] + 6, INK, 1.2 * ua, 1.2)
        fr.text((user[0], user[1] + 42), "you", 24, "SemiBold", col=MUTED, alpha=ua, anchor="mm")
        # engine running across the corpus (question 2)
        run = fade(t, tt[4] + 0.6, tt[4] + 1.0, tt[5], tt[5] + 0.6)
        if run > 0.01:
            c = scr["corpus"]
            for k in range(23):
                px = c[0] - 150 + (k % 8) * 42
                py = c[1] + 110 + (k // 8) * 34
                on = ease(t, tt[4] + 0.6 + 0.05 * k, tt[4] + 0.9 + 0.05 * k)
                fr.splat([px], [py], SKY, 2.2 * run * on, 6)
            fr.text((c[0], c[1] + 225), "all 23 datasets", 24, "SemiBold", col=SKY, alpha=run, anchor="mm")
        # bubbles
        a = fade(t, q1 - 0.8, q1, D - 0.8, D)
        bubble(fr, 1850, 190, "Is SPP1 higher in microglia in Parkinson's disease?", a, side="r", width=500, size=26)
        a = fade(t, ev["q1_back"][0] + 0.8, ev["q1_back"][0] + 1.4, t2 - 0.4, t2 + 0.2)
        if a > 0.01:
            c = scr["db"]
            fr.text((c[0], c[1] - 175), "ma2025-C11  ·  supported  ·  high certainty", 24, "SemiBold", col=TEAL, alpha=a, anchor="mm")
        a = fade(t, ev["q1_ans"][0] + 0.9, ev["q1_ans"][0] + 1.5, D - 0.8, D)
        bubble(fr, 1280, 330, "Yes: supported, high certainty. SPP1, CSTB and CTSD rise in 16 datasets "
                              "(claim ma2025-C11, with its tests).", a, side="l", width=520, size=26,
               border=(46, 230, 201), col=INK)
        a = fade(t, tt[0] - 0.8, tt[0], D - 0.8, D)
        bubble(fr, 1850, 520, "Do these genes rise with disease stage, in every dataset?", a, side="r", width=500, size=26)
        a = fade(t, tt[1] + 0.9, tt[1] + 1.3, tt[2] + 0.4, tt[2] + 1.0)
        if a > 0.01:
            c = scr["db"]
            fr.text((c[0], c[1] - 175), "no claim answers this yet", 24, "SemiBold", col=CORAL, alpha=a, anchor="mm")
        a = fade(t, tt[2] + 0.9, tt[2] + 1.3, tt[4], tt[4] + 0.6)
        if a > 0.01:
            c = scr["registry"]
            fr.text((c[0], c[1] - 175), "donor score ~ stage  ·  calibrated", 24, "SemiBold", col=GOLD, alpha=a, anchor="mm")
        a = fade(t, tt[5] + 0.9, tt[5] + 1.3, D - 0.8, D)
        if a > 0.01:
            c = scr["db"]
            fr.text((c[0], c[1] - 175), "new finding stored  ·  rated like a claim", 24, "SemiBold", col=LILAC, alpha=a, anchor="mm")
        a = fade(t, tt[6] + 0.9, tt[6] + 1.5, D - 0.8, D)
        bubble(fr, 1280, 680, "New analysis done: here is the verdict and its certainty, with every dataset's "
                              "test. Saved for the next person who asks.", a, side="l", width=520, size=26,
               border=(46, 230, 201))


# ===================================================================================================== applications, close
class CloseOk(Scene):
    def __init__(self, entry):
        super().__init__(entry)
        self.oct = Octopus(n=48000, seed=4)

    def draw(self, fr, t):
        D = self.D
        cam = Camera.orbit(-25 + 30 * t / D, 6, 7.8, target=(2.15, 0.1, 0), fov=40)
        E.dust(fr, cam, t)
        P, col, inten = self.oct.points(t, center=(0, 0.1, 0), scale=1.15)
        fr.points3d(cam, P, col, 0.085 * inten, 0.0045, max_r=5)
        x0 = 1010
        a = fade(t, 0.3, 1.1, D - 1.2, D - 0.3)
        fr.text((x0, 330), "oktopy", 110, "Black", col=LILAC, alpha=a, anchor="ls", tracking=4)
        parts = (("Every claim.", "Every claim"), ("Every dataset.", "Every dataset"), ("Donor by donor.", "Donor by donor"))
        for k, (s_, phrase) in enumerate(parts):
            ts = self.word(0, phrase) - 0.15
            ak = fade(t, ts, ts + 0.5, D - 1.2, D - 0.3)
            dx = 20 * (1 - ease_out(t, ts, ts + 0.7))
            fr.text((x0 + dx, 430 + 70 * k), s_, 54, "Bold", col=TEAL if k == 2 else INK, alpha=ak, anchor="ls")
        ts = self.L[1]
        a2 = fade(t, ts, ts + 0.8, D - 1.2, D - 0.3)
        fr.text((x0, 700), "A living record of what single-cell studies agree on,", 30, "Regular", col=INK, alpha=0.85 * a2, anchor="ls")
        fr.text((x0, 742), "ready for the next field.", 30, "Regular", col=INK, alpha=0.85 * a2, anchor="ls")
        a3 = fade(t, ts + 1.0, ts + 1.8, D - 1.2, D - 0.3)
        fr.text((x0, 840), "Parkinson's disease   github.com/sergiomarco25/pd-sc-claims", 24, "Medium", col=MUTED, alpha=a3, anchor="ls")
        fr.text((x0, 878), "Alzheimer's disease    github.com/sergiomarco25/ad-sc-claims", 24, "Medium", col=MUTED, alpha=a3, anchor="ls")


# ===================================================================================================== the drawing
class Drawing:
    """The framework as one still picture: the four pieces around the engine, what flows along each tentacle, and
    the numbered path of a question. Layout in 1080p units, scaled by U (VIDEO_SCALE=2 renders it at 4K)."""
    CARDS = {"db": (330, 300), "corpus": (330, 780), "registry": (1590, 300), "agent": (1590, 780)}
    CW, CH = 260, 153
    PINK = hexrgb("#FF7EB6")

    def __init__(self):
        self.oct = Octopus(n=80000, seed=9)
        self.tex = {k: piece_tex(k, 0.0, scale=max(2, int(2 * U))) for k in PIECES}

    def draw(self, fr, t=2.0):
        u, CW, CH, PINK = U, self.CW, self.CH, self.PINK
        dist = 9.6
        cam = Camera(eye=(0, 0, dist), target=(0, 0, 0), fov=38)
        E.dust(fr, cam, t, inten=0.07)

        def world(x, y):
            return np.array([(x * u - W / 2) * dist / cam.focal, -(y * u - H / 2) * dist / cam.focal, 0.0])

        targets, weights = [None] * 8, np.zeros(8)
        for key, (cx, cy) in self.CARDS.items():
            ex = cx + (CW if cx < 960 else -CW) - (14 if cx < 960 else -14)
            targets[PIECES[key][2]], weights[PIECES[key][2]] = world(ex, cy + 40), 1.0
        P, col, inten = self.oct.points(t, center=world(960, 470), scale=1.0, targets=targets, weights=weights)
        fr.points3d(cam, P, col, 0.075 * inten, 0.0045, max_r=5 * u)
        d = ImageDraw.Draw(fr.type)
        for key, (cx, cy) in self.CARDS.items():
            tex = self.tex[key].resize((int(2 * CW * u), int(2 * CH * u)))
            fr.type.alpha_composite(tex, (int((cx - CW) * u), int((cy - CH) * u)))

        def T(x, y, s, size, weight="Regular", col=INK, anchor="mm", fam="Display"):
            fr.text((x * u, y * u), s, int(size * u), weight, family=fam, col=col, anchor=anchor)

        def path(pts, col, dashed=False, heads=(False, True)):
            pts = np.asarray(pts, float) * u
            if len(pts) == 3:   # quadratic curve through a control point
                s = np.linspace(0, 1, 400)[:, None]
                q = (1 - s) ** 2 * pts[0] + 2 * (1 - s) * s * pts[1] + s ** 2 * pts[2]
            else:
                q = np.concatenate([a + (b - a) * np.linspace(0, 1, int(max(2, np.hypot(*(b - a)) / 2)))[:, None]
                                    for a, b in zip(pts[:-1], pts[1:])])
            if dashed:
                L = np.concatenate([[0], np.cumsum(np.hypot(*np.diff(q, axis=0).T))])
                q = q[(L / (12 * u)) % 2 < 1.1]
            fr.splat(q[:, 0], q[:, 1], col, 0.55, 1.1 * u)
            for end, on in ((0, heads[0]), (1, heads[1])):
                if not on:
                    continue
                a, b = (q[8], q[0]) if end == 0 else (q[-9], q[-1])
                v = (b - a) / (np.hypot(*(b - a)) + 1e-9)
                n = np.array([-v[1], v[0]])
                tri = [b, b - v * 16 * u + n * 8 * u, b - v * 16 * u - n * 8 * u]
                d.polygon([tuple(p_) for p_ in tri], fill=tuple(int(255 * c) for c in col) + (255,))

        def badge(x, y, n):
            fr.splat([x * u], [y * u], PINK, 2.0, 14 * u)
            d.ellipse([(x - 16) * u, (y - 16) * u, (x + 16) * u, (y + 16) * u], fill=(10, 14, 26, 240),
                      outline=tuple(int(255 * c) for c in PINK) + (255,), width=max(2, int(3 * u)))
            T(x, y + 1, str(n), 19, "Bold", col=PINK)

        # header and outputs
        T(70, 62, "oktopy", 50, "Black", col=LILAC, anchor="lm")
        T(262, 66, "the pieces, how they interact, and what happens when you ask a question", 24, "Light", anchor="lm")
        T(960, 118, "open outputs:  claim store  ·  knowledge graph  ·  atlas  ·  releases  ·  MCP server",
          18, "Medium", col=MUTED)
        # where the pieces come from
        T(330, 128, "papers (PD 18, AD 8)  →  AI extraction, schema check", 17, "Medium", col=TEAL)
        T(330, 952, "public datasets (PD 18, AD 5)  →  loaders, harmonise", 17, "Medium", col=SKY)
        T(1590, 128, "single-cell best practices + benchmarks", 17, "Medium", col=GOLD)
        # what flows along each tentacle
        T(720, 400, "claims  ⇄  tests, verdicts", 17, "SemiBold", col=TEAL)
        T(720, 690, "donor-level profiles", 17, "SemiBold", col=SKY)
        T(1200, 400, "calibrated methods", 17, "SemiBold", col=GOLD)
        T(1200, 690, "new analyses, answers", 17, "SemiBold", col=PINK)
        T(960, 800, "engine: re-test everywhere  ·  pool  ·  rate (verdict + certainty)", 19, "SemiBold", col=LILAC)
        # the user
        ux, uy = 1590, 1020
        fr.splat([ux * u], [(uy - 26) * u], INK, 1.6, 10 * u)
        fr.line2d((ux - 26) * u, (uy + 8) * u, (ux + 26) * u, (uy + 8) * u, INK, 1.2, 1.2 * u)
        T(ux + 46, uy - 8, "you", 22, "Bold", anchor="lm")
        # the path of a question
        path([(ux - 40, uy - 30), (ux - 40, 975), (ux - 40, 935)], PINK, dashed=True, heads=(True, True))
        badge(ux - 74, 985, 1)
        path([(1330, 690), (960, 180), (590, 300)], PINK, dashed=True, heads=(True, True))
        badge(960, 230, 2)
        badge(640, 230, 3)
        path([(1680, 627), (1680, 540), (1680, 453)], PINK, dashed=True)
        badge(1712, 540, 4)
        path([(905, 560), (760, 660), (592, 735)], PINK, dashed=True)
        badge(800, 600, 5)
        path([(905, 395), (760, 330), (592, 300)], PINK, dashed=True)
        badge(780, 330, 6)
        # legend
        steps = ["You ask a question in plain language; the AI agent takes it.",
                 "The agent searches the claim database.",
                 "Found: it answers with the verdict, its certainty and the claims it rests on.",
                 "Not found: it picks calibrated methods from the method registry,",
                 "runs a new donor-level analysis in every dataset of the corpus,",
                 "rates the result like a claim, stores it as a finding, and answers you."]
        x0, y0 = 600, 845
        d.rounded_rectangle([x0 * u, y0 * u, 1320 * u, (y0 + 210) * u], radius=int(14 * u), fill=(9, 13, 24, 225),
                            outline=(255, 126, 182, 150), width=max(1, int(2 * u)))
        T(x0 + 22, y0 + 24, "WHEN YOU ASK A QUESTION", 15, "Bold", col=PINK, anchor="lm")
        for i, s_ in enumerate(steps):
            T(x0 + 22, y0 + 56 + 26 * i, f"{i + 1}", 15, "Bold", col=PINK, anchor="lm")
            T(x0 + 44, y0 + 56 + 26 * i, s_, 15, "Regular", anchor="lm", fam="Text")


S.SCENE_CLASSES.update({"opening": OpeningOk, "need": NeedOk, "framework": Framework, "registry": Registry,
                        "living": Living, "question": Question, "close": CloseOk})
S.CHAPTERS.clear()
S.CHAPTERS.update({"need": "The need", "donors": "Donors, not nuclei", "framework": "The framework",
                   "claims": "Claim database", "harmonise": "Data corpus", "registry": "Method registry",
                   "retest": "Re-test everywhere", "rating": "Rate the evidence", "results": "Two applications",
                   "living": "Living evidence", "question": "Ask a question", "outputs": "Open outputs"})
