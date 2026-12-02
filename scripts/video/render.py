"""Render the project video's scenes (video environment: numpy, scipy, PIL, ffmpeg).

  python -I scripts/video/render.py BUILD_DIR stills [SCENE...]   review frames: BUILD_DIR/stills/<scene>_<t>.png
  python -I scripts/video/render.py BUILD_DIR video [SCENE...]    BUILD_DIR/segments/<nn>_<scene>.mp4 (parallel chunks)
BUILD_DIR holds assets/ (data_prep.py) and timeline.json (narrate.py). Workers: SLURM_CPUS_PER_TASK (or all cores).
"""
import json
import os
import shutil
import subprocess
import sys
from multiprocessing import Pool
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np  # noqa: E402
from PIL import Image  # noqa: E402

import engine as E  # noqa: E402
import scenes as S  # noqa: E402
import oktopy_scenes as OK  # noqa: E402

BUILD = Path(sys.argv[1])
FF = shutil.which("ffmpeg") or str(Path(sys.executable).parent / "ffmpeg")
TL = json.load(open(BUILD / "timeline.json"))
CH_ORDER = [s["scene"] for s in TL["scenes"] if s["scene"] in S.CHAPTERS]
_cache = {}


def scene_obj(name):
    if name not in _cache:
        S.load(BUILD / "assets")
        entry = next(s for s in TL["scenes"] if s["scene"] == name)
        _cache[name] = (entry, S.SCENE_CLASSES[name](entry))
    return _cache[name]


def frame(name, t):
    entry, sc = scene_obj(name)
    fr = E.Frame(entry["start"] + t)
    sc.draw(fr, t)
    if name in S.CHAPTERS:
        E.chapter(fr, t, CH_ORDER.index(name) + 1, S.CHAPTERS[name], entry["dur"])
    E.progress(fr, min(1.0, (entry["start"] + t) / TL["total"]))
    return fr.image()


def still(args):
    name, t = args
    img = frame(name, t)
    out = BUILD / "stills" / f"{name}_{t:05.1f}.png"
    Image.fromarray(img).save(out)
    return str(out)


def chunk(args):
    name, i0, i1, out = args
    p = subprocess.Popen([FF, "-y", "-loglevel", "error", "-f", "rawvideo", "-pix_fmt", "rgb24", "-s", f"{E.W}x{E.H}",
                          "-r", str(E.FPS), "-i", "-", "-c:v", "libx264", "-preset", "medium", "-crf", "14",
                          "-pix_fmt", "yuv420p", "-r", str(E.FPS), str(out)], stdin=subprocess.PIPE)
    for i in range(i0, i1):
        p.stdin.write(frame(name, i / E.FPS).tobytes())
    p.stdin.close()
    p.wait()
    return out


def main():
    mode = sys.argv[2]
    if mode == "drawing":   # the framework drawing as one still (VIDEO_SCALE=2 for 4K)
        S.load(BUILD / "assets")
        fr = E.Frame(2.0)
        OK.Drawing().draw(fr, 2.0)
        out = BUILD / f"oktopy_framework_{E.W}x{E.H}.png"
        Image.fromarray(fr.image(grain=0.006)).save(out)
        print(out)
        return
    names = sys.argv[3:] or [s["scene"] for s in TL["scenes"]]
    workers = int(os.environ.get("SLURM_CPUS_PER_TASK", os.cpu_count() or 4))
    if mode == "stills":
        (BUILD / "stills").mkdir(exist_ok=True)
        jobs = []
        for s in TL["scenes"]:
            if s["scene"] not in names:
                continue
            ts = [ln["start"] + 0.75 * ln["dur"] for ln in s["lines"]] + [s["dur"] * 0.5]
            jobs += [(s["scene"], round(float(t), 1)) for t in sorted(set(ts))]
        with Pool(min(workers, len(jobs))) as pool:
            for out in pool.imap_unordered(still, jobs):
                print(out, flush=True)
        return
    seg = BUILD / "segments"
    (seg / "chunks").mkdir(parents=True, exist_ok=True)
    jobs, plan = [], {}
    for s in TL["scenes"]:
        if s["scene"] not in names:
            continue
        n = int(np.ceil(s["dur"] * E.FPS)) + 1
        k = max(1, min(workers, n // 45))
        edges = np.linspace(0, n, k + 1).astype(int)
        parts = []
        for j in range(k):
            out = seg / "chunks" / f"{s['index']:02d}_{s['scene']}_{j:03d}.mp4"
            jobs.append((s["scene"], int(edges[j]), int(edges[j + 1]), out))
            parts.append(out)
        plan[s["scene"]] = (s["index"], parts)
    jobs.sort(key=lambda j: -(j[2] - j[1]))
    with Pool(workers) as pool:
        for out in pool.imap_unordered(chunk, jobs):
            print("chunk", Path(out).name, flush=True)
    for name, (idx, parts) in plan.items():
        lst = seg / "chunks" / f"{idx:02d}_{name}.txt"
        lst.write_text("".join(f"file '{p}'\n" for p in parts))
        subprocess.run([FF, "-y", "-loglevel", "error", "-f", "concat", "-safe", "0", "-i", str(lst), "-c", "copy",
                        str(seg / f"{idx:02d}_{name}.mp4")], check=True)
        print("segment", name, flush=True)


if __name__ == "__main__":
    main()
