"""A small 3D renderer for the project video: perspective camera, glowing particles with depth-dependent size and
bloom, antialiased solids (painter's algorithm), textured cards in perspective, animated 2D type. numpy, scipy, PIL."""
from functools import lru_cache

import numpy as np
from PIL import Image, ImageDraw, ImageFont
from scipy.ndimage import gaussian_filter, zoom

import os
SCALE = float(os.environ.get("VIDEO_SCALE", "1"))
W, H, FPS = int(1920 * SCALE), int(1080 * SCALE), 30
FONT = "/usr/share/fonts/redhat/RedHat{family}-{weight}.otf"


def hexrgb(h):
    h = h.lstrip("#")
    return np.array([int(h[i:i + 2], 16) / 255 for i in (0, 2, 4)], np.float32)


# palette: deep navy space, one accent per meaning
BG_TOP, BG_BOT = hexrgb("#03050B"), hexrgb("#0A1426")
INK, MUTED, FAINT = hexrgb("#EEF2F8"), hexrgb("#8C97AD"), hexrgb("#3A4560")
TEAL, SKY, AMBER, CORAL = hexrgb("#2EE6C9"), hexrgb("#4FC3F7"), hexrgb("#FFB547"), hexrgb("#FF5C7A")
VIOLET, LIME, ORANGE, PINK = hexrgb("#9D8CFF"), hexrgb("#7CF29A"), hexrgb("#FF8A5B"), hexrgb("#F58FC6")
SLATE, PALE = hexrgb("#62708F"), hexrgb("#8FB8FF")
OUTCOME = {4: TEAL, 3: PALE, 2: SLATE, 1: CORAL}          # reproduced, direction only, not reproduced, contradicted
CLASS_COLORS = {"Oligodendrocytes": SKY, "Astrocytes": AMBER, "Microglia": CORAL, "OPCs": VIOLET,
                "Excitatory neurons": LIME, "Neurons (other)": TEAL, "Endothelial": ORANGE, "Pericytes": PINK}


# ------------------------------------------------------------------ easing
def clamp01(x):
    return np.clip(x, 0.0, 1.0)


def ramp(t, a, b):
    """0 before a, 1 after b, linear between."""
    return clamp01((t - a) / max(b - a, 1e-6))


def smooth(x):
    x = clamp01(x)
    return x * x * (3 - 2 * x)


def ease(t, a, b):
    """Smooth ease-in-out from time a to b (cubic)."""
    x = ramp(t, a, b)
    return np.where(x < 0.5, 4 * x ** 3, 1 - (-2 * x + 2) ** 3 / 2) if np.ndim(x) else (
        4 * x ** 3 if x < 0.5 else 1 - (-2 * x + 2) ** 3 / 2)


def ease_out(t, a, b, k=5.0):
    x = ramp(t, a, b)
    return (1 - np.exp(-k * x)) / (1 - np.exp(-k))


def fade(t, a, b, c, d):
    """Fade in over [a, b], hold, fade out over [c, d]."""
    return smooth(ramp(t, a, b)) * (1 - smooth(ramp(t, c, d)))


# ------------------------------------------------------------------ camera
class Camera:
    def __init__(self, eye, target=(0, 0, 0), up=(0, 1, 0), fov=38.0, roll=0.0):
        self.eye, self.target = np.asarray(eye, np.float64), np.asarray(target, np.float64)
        f = self.target - self.eye
        f /= np.linalg.norm(f)
        r = np.cross(f, up)
        r /= np.linalg.norm(r)
        u = np.cross(r, f)
        if roll:
            c, s = np.cos(roll), np.sin(roll)
            r, u = c * r + s * u, -s * r + c * u
        self.f, self.r, self.u = f, r, u
        self.focal = 0.5 * H / np.tan(np.radians(fov) / 2)

    @classmethod
    def orbit(cls, azim, elev, dist, target=(0, 0, 0), fov=38.0, roll=0.0):
        a, e = np.radians(azim), np.radians(elev)
        t = np.asarray(target, np.float64)
        eye = t + dist * np.array([np.cos(e) * np.sin(a), np.sin(e), np.cos(e) * np.cos(a)])
        return cls(eye, t, fov=fov, roll=roll)

    def project(self, P):
        d = np.asarray(P, np.float64) - self.eye
        z = d @ self.f
        zs = np.where(z > 1e-3, z, np.nan)
        x = W / 2 + self.focal * (d @ self.r) / zs
        y = H / 2 - self.focal * (d @ self.u) / zs
        return x, y, z, self.focal / zs


# ------------------------------------------------------------------ frame
SIGMAS = (0.75, 1.5, 3.0, 6.0, 12.0)   # particle blur classes (pixels at full resolution)
DOWN = (1, 1, 2, 2, 4)                 # resolution divisor per class


def upsample(a, d):
    """Bilinear upsampling of an (h, w, 3) float image by d, channel by channel with PIL (fast)."""
    if d == 1:
        return a
    out = np.empty((H, W, 3), np.float32)
    for c in range(3):
        out[..., c] = np.asarray(Image.fromarray(np.ascontiguousarray(a[..., c], np.float32), "F").resize((W, H), Image.BILINEAR))
    return out


@lru_cache(maxsize=4)
def background(seed=0):
    yy = np.linspace(0, 1, H, dtype=np.float32)[:, None, None]
    xx = np.linspace(-1, 1, W, dtype=np.float32)[None, :, None]
    bg = BG_TOP * (1 - yy) + BG_BOT * yy
    r = np.sqrt((xx * 0.9) ** 2 + ((yy - 0.45) * 1.6) ** 2)
    bg = bg + np.float32(0.05) * np.exp(-r ** 2 * 2.2) * hexrgb("#1B3A6B")
    vig = 1 - 0.55 * clamp01(r - 0.35) ** 1.6
    return (bg * vig).astype(np.float32)


class Frame:
    """Accumulates glowing particles and lines, solid drawings and 2D type; `image()` composes them."""

    def __init__(self, t=0.0, bg=True):
        self.t = t
        self.glow = [np.zeros((H // d, W // d, 3), np.float32) for d in DOWN]
        self.base = background().copy() if bg else np.zeros((H, W, 3), np.float32)
        self.over = None   # PIL RGBA overlay at 2x (solids, cards) composited before type
        self.type = Image.new("RGBA", (W, H), (0, 0, 0, 0))
        self.flash = 0.0
        self.dark = None
        self.exposure = 1.8

    def scrim(self, x0, y0, x1, y1, strength=0.6, feather=40):
        """Soft dark panel behind type (keeps text legible over bright particles)."""
        if strength <= 0.003:
            return
        if self.dark is None:
            self.dark = np.zeros((H // 4, W // 4), np.float32)
        m = np.zeros_like(self.dark)
        m[int(max(y0, 0) // 4):int(min(y1, H) // 4), int(max(x0, 0) // 4):int(min(x1, W) // 4)] = 1
        self.dark = np.maximum(self.dark, (gaussian_filter(m, feather / 4) * float(strength)).astype(np.float32))

    # particles: positions on screen, colour (N,3) or (3,), intensity, radius in pixels
    def splat(self, x, y, col, inten, radius):
        x, y = np.asarray(x, np.float64), np.asarray(y, np.float64)
        n = x.size
        col = np.broadcast_to(np.asarray(col, np.float32), (n, 3))
        inten = np.broadcast_to(np.asarray(inten, np.float32), (n,))
        radius = np.broadcast_to(np.asarray(radius, np.float32), (n,))
        ok = np.isfinite(x) & np.isfinite(y) & (inten > 1e-4) & (x > -40) & (x < W + 40) & (y > -40) & (y < H + 40)
        if not ok.any():
            return
        x, y, col, inten, radius = x[ok], y[ok], col[ok], inten[ok], radius[ok]
        cls = np.searchsorted((np.array(SIGMAS[:-1]) + np.array(SIGMAS[1:])) / 2, radius)
        for k in np.unique(cls):
            m = cls == k
            d = DOWN[k]
            s = SIGMAS[k]
            # brightness: a point of any size peaks at about `inten`
            w = inten[m] * (2 * np.pi * (s / d) ** 2) ** 0.85
            buf = self.glow[k]
            hh, ww = buf.shape[:2]
            xs, ys = x[m] / d - 0.5, y[m] / d - 0.5
            x0, y0 = np.floor(xs).astype(np.int64), np.floor(ys).astype(np.int64)
            fx, fy = (xs - x0).astype(np.float32), (ys - y0).astype(np.float32)
            c = col[m] * w[:, None]
            xi = np.concatenate([x0, x0 + 1, x0, x0 + 1])
            yi = np.concatenate([y0, y0, y0 + 1, y0 + 1])
            wt = np.concatenate([(1 - fx) * (1 - fy), fx * (1 - fy), (1 - fx) * fy, fx * fy])
            ok2 = (xi >= 0) & (xi < ww) & (yi >= 0) & (yi < hh)
            flat = (yi * ww + xi)[ok2]
            cc = np.tile(c, (4, 1))[ok2] * wt[ok2, None]
            for ch in range(3):
                buf[..., ch] += np.bincount(flat, cc[:, ch], minlength=hh * ww).reshape(hh, ww).astype(np.float32)

    def points3d(self, cam, P, col, inten=1.0, size=1.0, depth_fade=None, min_r=0.6, max_r=14.0):
        """World-space particles: radius grows as they approach (size = radius in world units x focal / z)."""
        x, y, z, s = cam.project(P)
        r = np.clip(np.asarray(size) * s, min_r, max_r)
        i = np.asarray(inten, np.float32) * np.ones_like(x, np.float32)
        if depth_fade is not None:
            near, far = depth_fade
            i = i * np.clip((far - z) / (far - near), 0, 1) * np.clip((z - 0.15) / 0.6, 0, 1)
        self.splat(x, y, col, i, r)
        return x, y, z

    def line3d(self, cam, a, b, col, inten=0.6, radius=0.9, step=2.0):
        """Glowing segments between rows of a and b (N,3), sampled every `step` pixels on screen."""
        a, b = np.atleast_2d(a), np.atleast_2d(b)
        xa, ya, za, _ = cam.project(a)
        xb, yb, zb, _ = cam.project(b)
        L = np.hypot(xb - xa, yb - ya)
        ok = np.isfinite(L)
        if not ok.any():
            return
        n = np.clip(np.nan_to_num(L / step), 2, 2000).astype(int)
        col = np.broadcast_to(np.asarray(col, np.float32), (len(a), 3))
        inten = np.broadcast_to(np.asarray(inten, np.float32), (len(a),))
        idx = np.repeat(np.arange(len(a))[ok], n[ok])
        u = np.concatenate([np.linspace(0, 1, k) for k in n[ok]])
        self.splat(xa[idx] + (xb - xa)[idx] * u, ya[idx] + (yb - ya)[idx] * u, col[idx],
                   inten[idx] * 0.5, np.full(idx.size, radius))

    def line2d(self, x0, y0, x1, y1, col, inten=0.6, radius=0.9):
        n = int(max(2, np.hypot(x1 - x0, y1 - y0) / 1.5))
        u = np.linspace(0, 1, n)
        self.splat(x0 + (x1 - x0) * u, y0 + (y1 - y0) * u, col, inten * 0.5, radius)

    # solids and cards: drawn on a 2x supersampled RGBA layer
    def solid(self):
        if self.over is None:
            self.over = Image.new("RGBA", (W * 2, H * 2), (0, 0, 0, 0))
            self._draw = ImageDraw.Draw(self.over)
        return self._draw

    def polygon(self, pts, fill, alpha=1.0, outline=None):
        d = self.solid()
        pts = [(float(x) * 2, float(y) * 2) for x, y in pts]
        f = tuple(int(255 * c) for c in np.clip(fill, 0, 1)) + (int(255 * alpha),)
        o = None if outline is None else tuple(int(255 * c) for c in np.clip(outline, 0, 1)) + (int(255 * alpha),)
        d.polygon(pts, fill=f, outline=o)

    def card(self, cam, tex, center, right, up, alpha=1.0):
        """Texture `tex` (PIL RGBA) on a 3D rectangle: centre, half-width vector `right`, half-height vector `up`."""
        c, r, u = (np.asarray(v, np.float64) for v in (center, right, up))
        corners = np.array([c - r + u, c + r + u, c + r - u, c - r - u])
        x, y, z, _ = cam.project(corners)
        if not np.all(np.isfinite(x)) or np.any(z < 0.2):
            return
        warp(self.solid() and self.over, tex, np.c_[x * 2, y * 2], alpha)

    def text(self, xy, s, size=40, weight="Regular", family="Display", col=INK, alpha=1.0, anchor="la", tracking=0,
             shadow=True):
        draw_text(self.type, xy, s, size, weight, family, col, alpha, anchor, tracking, shadow)

    def image(self, grain=0.012, seed=None):
        acc = np.zeros((H, W, 3), np.float32)
        for buf, s, d in zip(self.glow, SIGMAS, DOWN):
            if not buf.any():
                continue
            acc += upsample(gaussian_filter(buf, (s / d, s / d, 0), truncate=2.5), d)
        # bloom from a quarter-resolution copy
        small = acc.reshape(H // 4, 4, W // 4, 4, 3).mean((1, 3))
        bloom = gaussian_filter(small, (4, 4, 0)) * 0.32 + gaussian_filter(small, (14, 14, 0)) * 0.22
        acc += upsample(bloom, 4)
        acc *= self.exposure
        # hue-preserving tone map, with white cores only where it is very bright
        lum = acc.max(-1, keepdims=True)
        glow = acc * ((1 - np.exp(-1.25 * lum)) / (lum + 1e-6))
        wcore = 0.45 * clamp01((lum - 2.5) / 8.0)
        glow = glow * (1 - wcore) + wcore
        img = 1 - (1 - self.base) * (1 - glow)
        if self.over is not None:
            ov = np.asarray(self.over.resize((W, H), Image.LANCZOS), np.float32) / 255
            a = ov[..., 3:4]
            img = img * (1 - a) + ov[..., :3] * a
            # solids glow softly too
            img = 1 - (1 - img) * (1 - 0.22 * upsample(gaussian_filter(ov[::4, ::4, :3] * a[::4, ::4], (6, 6, 0)), 4))
        if self.dark is not None:
            dk = np.asarray(Image.fromarray(np.ascontiguousarray(self.dark, np.float32), "F").resize((W, H), Image.BILINEAR))
            img = img * (1 - np.clip(dk, 0, 0.92))[..., None]
        ty = np.asarray(self.type, np.float32) / 255
        a = ty[..., 3:4]
        img = img * (1 - a) + ty[..., :3] * a
        if self.flash:
            img = 1 - (1 - img) * (1 - self.flash)
        img = img + grain_tex(int(self.t * FPS) % 12) * grain
        return (np.clip(np.nan_to_num(img), 0, 1) * 255 + 0.5).astype(np.uint8)


@lru_cache(maxsize=12)
def grain_tex(k):
    g = np.random.default_rng(k).standard_normal((H // 2, W // 2, 1)).astype(np.float32)
    return g.repeat(2, 0).repeat(2, 1)


# ------------------------------------------------------------------ type and textures
FALLBACK = "\u2192\u2190\u21c4\u21c6\u2194\u21d2"   # glyphs the Red Hat fonts lack: drawn with DejaVu Sans


@lru_cache(maxsize=64)
def font(size, weight="Regular", family="Display"):
    if family == "Sym":
        import matplotlib
        import os as _os
        return ImageFont.truetype(_os.path.join(matplotlib.get_data_path(), "fonts/ttf/DejaVuSans.ttf"), int(size))
    return ImageFont.truetype(FONT.format(family=family, weight=weight), int(size))


def runs(s):
    """Split text into (chunk, is_symbol) runs for the fallback font."""
    out, cur, sym = [], "", None
    for ch in s:
        k = ch in FALLBACK
        if sym is None or k == sym:
            cur += ch
        else:
            out.append((cur, sym))
            cur = ch
        sym = k
    if cur:
        out.append((cur, sym))
    return out


def draw_text(img, xy, s, size=40, weight="Regular", family="Display", col=INK, alpha=1.0, anchor="la", tracking=0,
              shadow=True):
    if alpha <= 0.003 or not s:
        return
    f = font(size, weight, family)
    d = ImageDraw.Draw(img)
    rgba = tuple(int(255 * c) for c in np.clip(col, 0, 1)) + (int(255 * min(alpha, 1)),)
    if tracking:
        # letter-spaced: lay out glyph by glyph
        widths = [f.getlength(ch) + tracking for ch in s]
        total = sum(widths) - tracking
        x, y = xy
        if anchor[0] == "m":
            x -= total / 2
        elif anchor[0] == "r":
            x -= total
        for ch, w in zip(s, widths):
            if shadow:
                d.text((x + 2, y + 3), ch, font=f, fill=(0, 0, 0, int(rgba[3] * 0.45)), anchor="l" + anchor[1])
            d.text((x, y), ch, font=f, fill=rgba, anchor="l" + anchor[1])
            x += w
        return
    if any(ch in FALLBACK for ch in s):
        fs = font(size * 0.92, "Regular", "Sym")
        parts = runs(s)
        widths = [(fs if sym else f).getlength(c) for c, sym in parts]
        x, y = xy
        if anchor[0] == "m":
            x -= sum(widths) / 2
        elif anchor[0] == "r":
            x -= sum(widths)
        for (c, sym), w in zip(parts, widths):
            ff = fs if sym else f
            if shadow:
                d.text((x + 2, y + 3), c, font=ff, fill=(0, 0, 0, int(rgba[3] * 0.45)), anchor="l" + anchor[1])
            d.text((x, y), c, font=ff, fill=rgba, anchor="l" + anchor[1])
            x += w
        return
    if shadow:
        d.text((xy[0] + 2, xy[1] + 3), s, font=f, fill=(0, 0, 0, int(rgba[3] * 0.45)), anchor=anchor)
    d.text(xy, s, font=f, fill=rgba, anchor=anchor)


def rounded_tex(w, h, fill="#0E1A30", alpha=0.92, border="#2EE6C9", border_alpha=0.85, radius=26, scale=2):
    """A rounded glassy panel texture (RGBA), drawn at `scale` for crisp warping."""
    im = Image.new("RGBA", (w * scale, h * scale), (0, 0, 0, 0))
    d = ImageDraw.Draw(im)
    f = tuple(int(255 * c) for c in hexrgb(fill)) + (int(255 * alpha),)
    b = tuple(int(255 * c) for c in hexrgb(border)) + (int(255 * border_alpha),)
    d.rounded_rectangle([1, 1, w * scale - 2, h * scale - 2], radius=radius * scale, fill=f, outline=b,
                        width=max(2, 2 * scale))
    # soft top highlight
    hl = Image.new("RGBA", im.size, (0, 0, 0, 0))
    ImageDraw.Draw(hl).rounded_rectangle([3 * scale, 3 * scale, w * scale - 3 * scale, h * scale * 0.42],
                                         radius=radius * scale, fill=(255, 255, 255, 14))
    return Image.alpha_composite(im, hl)


def homography(src, dst):
    """3x3 matrix mapping src points (4,2) to dst points (4,2)."""
    A, bvec = [], []
    for (x, y), (u, v) in zip(src, dst):
        A.append([x, y, 1, 0, 0, 0, -u * x, -u * y])
        A.append([0, 0, 0, x, y, 1, -v * x, -v * y])
        bvec += [u, v]
    h = np.linalg.solve(np.array(A, float), np.array(bvec, float))
    return np.append(h, 1).reshape(3, 3)


def warp(dst, tex, quad, alpha=1.0):
    """Paste texture `tex` onto `dst` (PIL RGBA) so its corners land on quad (TL, TR, BR, BL), clipped to dst."""
    x0, y0 = np.floor(quad.min(0)).astype(int)
    x1, y1 = np.ceil(quad.max(0)).astype(int)
    X0, Y0 = max(x0, 0), max(y0, 0)
    X1, Y1 = min(x1, dst.size[0]), min(y1, dst.size[1])
    if X1 - X0 < 2 or Y1 - Y0 < 2 or (x1 - x0) * (y1 - y0) > 4e7:
        return
    tw, th = tex.size
    src = np.array([[0, 0], [tw, 0], [tw, th], [0, th]], float)
    Hm = homography(quad - [X0, Y0], src)          # output (local) -> texture
    coeffs = (Hm / Hm[2, 2]).ravel()[:8]
    patch = tex.transform((X1 - X0, Y1 - Y0), Image.PERSPECTIVE, tuple(coeffs), Image.BICUBIC)
    if alpha < 1:
        a = patch.getchannel("A").point(lambda v: int(v * alpha))
        patch.putalpha(a)
    dst.alpha_composite(patch, (int(X0), int(Y0)))


# ------------------------------------------------------------------ shared overlays
def chapter(fr, t, num, label, dur):
    """Top-left chapter mark: number, rule and label, sliding in."""
    a = fade(t, 0.3, 1.1, dur - 1.2, dur - 0.5)
    if a <= 0:
        return
    dx = (1 - ease_out(t, 0.3, 1.4)) * -30
    fr.text((96 + dx, 80), f"{num:02d}", 26, "Bold", col=TEAL, alpha=a, anchor="lm", tracking=2)
    w = 46 * ease_out(t, 0.4, 1.4)
    fr.line2d(140 + dx, 80, 140 + dx + w, 80, TEAL, inten=1.2 * a, radius=0.7)
    fr.text((200 + dx, 80), label.upper(), 22, "SemiBold", col=MUTED, alpha=a, anchor="lm", tracking=5)


def progress(fr, frac):
    fr.line2d(0, H - 3, W * frac, H - 3, TEAL, inten=0.5, radius=0.8)


def dust(fr, cam, t, n=1600, seed=11, spread=9.0, inten=0.10):
    """Faint drifting motes around the scene for depth (parallax)."""
    rng = np.random.default_rng(seed)
    P = rng.uniform(-spread, spread, (n, 3)).astype(np.float32)
    P[:, 1] += 0.08 * np.sin(t * 0.3 + P[:, 0])
    P[:, 0] += 0.05 * t
    fr.points3d(cam, P, hexrgb("#9FB6E0"), inten, 0.012, min_r=0.6, max_r=3.5)
