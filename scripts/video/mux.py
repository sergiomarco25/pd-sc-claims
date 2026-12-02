"""Assemble the project video: scene segments joined with transitions, the narration, a synthesised ambient music
bed that ducks under the voice, soft whooshes on scene changes, and captions (soft subtitle track + .srt).

Usage: <video env python> -I scripts/video/mux.py BUILD_DIR [OUT_NAME]
Needs BUILD_DIR/segments/<nn>_<scene>.mp4 (render.py) and BUILD_DIR/timeline.json (narrate.py).
Everything is generated here (no samples or music from elsewhere).
"""
import json
import shutil
import subprocess
import sys
import wave
from pathlib import Path

import numpy as np
from scipy.signal import fftconvolve, resample_poly, butter, sosfilt

BUILD = Path(sys.argv[1])
NAME = sys.argv[2] if len(sys.argv) > 2 else "claim_replication_video"
FF = shutil.which("ffmpeg") or str(Path(sys.executable).parent / "ffmpeg")
TL = json.load(open(BUILD / "timeline.json"))
SR = 48000
TOTAL = TL["total"]
N = int((TOTAL + 1.0) * SR)
rng = np.random.default_rng(3)


def read_wav(f):
    with wave.open(str(f), "rb") as r:
        sr = r.getframerate()
        a = np.frombuffer(r.readframes(r.getnframes()), np.int16).astype(np.float32) / 32768
    g = np.gcd(SR, sr)
    return resample_poly(a, SR // g, sr // g).astype(np.float32)


def narration():
    v = np.zeros(N, np.float32)
    for s in TL["scenes"]:
        for ln in s["lines"]:
            a = read_wav(ln["wav"])
            i0 = int((s["start"] + ln["start"]) * SR)
            v[i0:i0 + len(a)] += a[:max(0, N - i0)]
    return v


def note(f, t, detune=0.0):
    out = np.zeros_like(t)
    for k, amp in ((1, 1.0), (2, 0.35), (3, 0.16), (4, 0.07)):
        out += amp * np.sin(2 * np.pi * f * k * (1 + detune) * t + rng.uniform(0, 2 * np.pi))
    return out


def music():
    """Slow ambient pad: four chords (Am9, Fmaj7, C, G6/9), 8 s each, cross-faded, with sub bass and shimmer."""
    t = np.arange(N) / SR
    chords = [[110.0, 164.81, 220.0, 261.63, 329.63, 493.88], [87.31, 130.81, 220.0, 261.63, 329.63, 392.0],
              [130.81, 196.0, 261.63, 329.63, 392.0, 587.33], [98.0, 146.83, 196.0, 246.94, 293.66, 440.0]]
    seg = 8.0
    L = np.zeros(N, np.float32)
    R = np.zeros(N, np.float32)
    nseg = int(np.ceil(TOTAL / seg)) + 1
    for i in range(nseg):
        c = chords[i % 4]
        a0, a1 = int(max(0, (i * seg - 2.0)) * SR), int(min(N, ((i + 1) * seg + 2.0) * SR))
        if a0 >= N:
            break
        tt = t[a0:a1]
        env = np.clip(np.minimum((tt - (i * seg - 2.0)) / 2.0, ((i + 1) * seg + 2.0 - tt) / 2.0), 0, 1)
        env = 0.5 - 0.5 * np.cos(np.pi * env)
        l = sum(note(f, tt, -0.0015) * (0.9 if j else 0.6) for j, f in enumerate(c))
        r = sum(note(f, tt, 0.0015) * (0.9 if j else 0.6) for j, f in enumerate(c))
        sub = 0.8 * np.sin(2 * np.pi * c[0] / 2 * tt)
        L[a0:a1] += (l + sub) * env
        R[a0:a1] += (r + sub) * env
    # slow movement and gentle low-pass
    lfo = 0.75 + 0.25 * np.sin(2 * np.pi * t / 23.0)
    sos = butter(2, 2200, "low", fs=SR, output="sos")
    L, R = sosfilt(sos, L * lfo).astype(np.float32), sosfilt(sos, R * lfo).astype(np.float32)
    # shimmer: sparse high bell tones
    for k in range(int(TOTAL / 2.7)):
        t0 = k * 2.7 + rng.uniform(0, 1.2)
        f = rng.choice([880.0, 987.77, 1174.66, 1318.51, 1567.98])
        i0 = int(t0 * SR)
        n = int(3.5 * SR)
        if i0 + n >= N:
            break
        tt = np.arange(n) / SR
        b = 0.12 * np.sin(2 * np.pi * f * tt) * np.exp(-tt * 1.6) * (1 - np.exp(-tt * 60))
        pan = rng.uniform(0.2, 0.8)
        L[i0:i0 + n] += b * (1 - pan)
        R[i0:i0 + n] += b * pan
    # reverb: exponentially decaying noise
    ir_t = np.arange(int(3.2 * SR)) / SR
    ir = rng.standard_normal(len(ir_t)).astype(np.float32) * np.exp(-ir_t / 0.9)
    ir /= np.sqrt((ir ** 2).sum())
    L = 0.55 * L + 0.45 * fftconvolve(L, ir)[:N]
    R = 0.55 * R + 0.45 * fftconvolve(R, ir[::-1].copy())[:N]
    m = np.stack([L, R])
    return (m / np.abs(m).max()).astype(np.float32)


def whooshes():
    w = np.zeros((2, N), np.float32)
    for s in TL["scenes"]:
        if not s["transition"]:
            continue
        tc = s["start"] + s["dur"] - s["xfade"]
        n = int(1.6 * SR)
        i0 = int((tc - 0.6) * SR)
        if i0 < 0 or i0 + n > N:
            continue
        noise = rng.standard_normal(n).astype(np.float32)
        tt = np.arange(n) / n
        env = np.sin(np.pi * tt) ** 2
        out = np.zeros(n, np.float32)
        for k in range(16):  # sweeping band-pass, piecewise
            a, b = k * n // 16, (k + 1) * n // 16
            fc = 300 * (10 ** (1.3 * k / 15))
            sos = butter(2, [fc * 0.7, min(fc * 1.4, SR / 2 - 100)], "band", fs=SR, output="sos")
            out[a:b] = sosfilt(sos, noise[a:b])
        out = out * env
        out /= np.abs(out).max() + 1e-9
        w[0, i0:i0 + n] += out * 0.8
        w[1, i0:i0 + n] += out * 0.8
    return w


def boxcar(x, k):
    """Centred moving average in O(n) (running sum)."""
    c = np.concatenate([[0.0], np.cumsum(x, dtype=np.float64)])
    i = np.arange(len(x))
    lo, hi = np.clip(i - k // 2, 0, len(x)), np.clip(i + k - k // 2, 0, len(x))
    return ((c[hi] - c[lo]) / np.maximum(hi - lo, 1)).astype(np.float32)


def duck(voice):
    env = boxcar(np.abs(voice), int(0.25 * SR))
    g = 1 - 0.6 * np.clip(env / (env.max() * 0.25 + 1e-9), 0, 1)
    return boxcar(g, int(0.4 * SR))


def srt():
    def ts(x):
        h, m = int(x // 3600), int(x % 3600 // 60)
        return f"{h:02d}:{m:02d}:{x % 60:06.3f}".replace(".", ",")
    out, k = [], 1
    for s in TL["scenes"]:
        for ln in s["lines"]:
            text, t0, d = ln["text"].replace("S P P 1", "SPP1").replace("C S T B", "CSTB").replace("C T S D", "CTSD"), \
                s["start"] + ln["start"], ln["dur"]
            parts, cur = [], ""
            for w in text.split():
                if len(cur) + len(w) + 1 > 84 and cur:
                    parts.append(cur)
                    cur = w
                else:
                    cur = (cur + " " + w).strip()
            parts.append(cur)
            tot = sum(len(p) for p in parts)
            u = t0
            for p in parts:
                dd = d * len(p) / tot
                lines = [p] if len(p) <= 42 else [p[:p.rfind(" ", 0, len(p) // 2 + 8)], p[p.rfind(" ", 0, len(p) // 2 + 8) + 1:]]
                out.append(f"{k}\n{ts(u)} --> {ts(u + dd)}\n" + "\n".join(lines) + "\n")
                k += 1
                u += dd
    (BUILD / f"{NAME}.srt").write_text("\n".join(out))


def main():
    v = narration()
    m = music()
    w = whooshes()
    g = duck(v)
    mix = np.stack([v, v]) * 0.92 + m * 0.16 * g + w * 0.10
    fade_n = int(2.0 * SR)
    end = int(TOTAL * SR)
    mix[:, end - fade_n:end] *= np.linspace(1, 0, fade_n)
    mix[:, end:] = 0
    mix /= max(1.0, np.abs(mix).max() / 0.97)
    pcm = (np.clip(mix.T, -1, 1) * 32767).astype(np.int16)
    with wave.open(str(BUILD / "mix.wav"), "wb") as f:
        f.setnchannels(2)
        f.setsampwidth(2)
        f.setframerate(SR)
        f.writeframes(pcm.tobytes())
    srt()
    segs = sorted((BUILD / "segments").glob("[0-9][0-9]_*.mp4"))
    assert len(segs) == len(TL["scenes"]), (len(segs), len(TL["scenes"]))
    args = [FF, "-y", "-loglevel", "error"]
    for f in segs:
        args += ["-i", str(f)]
    args += ["-i", str(BUILD / "mix.wav"), "-i", str(BUILD / f"{NAME}.srt")]
    filt, prev = [], "0:v"
    for i, s in enumerate(TL["scenes"][:-1]):
        nxt = TL["scenes"][i + 1]
        out = f"v{i + 1}"
        filt.append(f"[{prev}][{i + 1}:v]xfade=transition={s['transition']}:duration={s['xfade']:.3f}:"
                    f"offset={nxt['start']:.3f}[{out}]")
        prev = out
    filt.append(f"[{prev}]trim=0:{TOTAL:.3f},fade=t=in:st=0:d=0.8,fade=t=out:st={TOTAL - 1.4:.3f}:d=1.4,"
                f"format=yuv420p[vout]")
    (BUILD / "filter.txt").write_text(";\n".join(filt))
    na = len(segs)
    args += ["-filter_complex", ";".join(filt), "-map", "[vout]", "-map", f"{na}:a",
             "-map", f"{na + 1}:s", "-c:v", "libx264", "-preset", "slow", "-crf", "17", "-r", "30",
             "-c:a", "aac", "-b:a", "192k", "-af", "loudnorm=I=-16:TP=-1.5:LRA=11", "-c:s", "mov_text",
             "-metadata:s:s:0", "language=eng", "-disposition:s:0", "0", "-movflags", "+faststart",
             "-t", f"{TOTAL:.3f}", str(BUILD / f"{NAME}.mp4")]
    subprocess.run(args, check=True)
    print("video:", BUILD / f"{NAME}.mp4", round(TOTAL / 60, 2), "min")


if __name__ == "__main__":
    main()
