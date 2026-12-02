"""Synthesise the narration with Piper (local model; no text leaves the machine) and lay out the timeline.

Usage: <video env python> -I scripts/video/narrate.py BUILD_DIR VOICE.onnx [LENGTH_SCALE]
Writes BUILD_DIR/audio/<scene>_<k>.wav and BUILD_DIR/timeline.json: per scene its start, duration, the transition into
the next scene, and each line's start and length (scene time), used by render.py for timing and by mux.py for audio
and captions.
"""
import json
import sys
import wave
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from script import GAP, LEAD, SCENES, TAIL, XFADE  # noqa: E402

BUILD, VOICE = Path(sys.argv[1]), sys.argv[2]
LS = float(sys.argv[3]) if len(sys.argv) > 3 else 1.06
from piper import PiperVoice, SynthesisConfig  # noqa: E402

voice = PiperVoice.load(VOICE)
cfg = SynthesisConfig(length_scale=LS, noise_scale=0.6, noise_w_scale=0.75)
(BUILD / "audio").mkdir(parents=True, exist_ok=True)
timeline, t = [], 0.0
for si, (name, trans, lines) in enumerate(SCENES):
    items, u = [], LEAD
    for k, text in enumerate(lines):
        f = BUILD / "audio" / f"{si:02d}_{name}_{k}.wav"
        with wave.open(str(f), "wb") as w:
            voice.synthesize_wav(text, w, syn_config=cfg)
        with wave.open(str(f), "rb") as r:
            d = r.getnframes() / r.getframerate()
        items.append({"wav": str(f), "text": text, "start": round(u, 3), "dur": round(d, 3)})
        u += d + GAP
    dur = u - GAP + TAIL + (XFADE if trans else 0)
    timeline.append({"scene": name, "index": si, "start": round(t, 3), "dur": round(dur, 3), "transition": trans,
                     "xfade": XFADE if trans else 0, "lines": items})
    t += dur - (XFADE if trans else 0)
    print(f"{name:12s} {dur:6.1f} s", flush=True)
json.dump({"total": round(t, 3), "scenes": timeline}, open(BUILD / "timeline.json", "w"), indent=1)
print("total", round(t / 60, 2), "min")
