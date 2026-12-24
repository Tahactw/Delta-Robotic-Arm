#!/usr/bin/env python3
"""Presentation assets from a finished run (issue #8).

Extracts stills at pick/carry/place moments and a short GIF from
results/delta_gazebo.mp4 using ffmpeg only (no OpenCV needed).
Moments come from results/run_result.json event times when present:
pick = first detect t + 1.2 s, carry = midpoint of the run,
place = last detect t + 4.5 s; otherwise 25/50/85% of duration.
Penetration sampling: also writes a 1 fps contact sheet so sampled
frames can be inspected for visible penetration (state the rate).
"""
import json, os, subprocess, sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
VIDEO = os.path.join(ROOT, "results", "delta_gazebo.mp4")
OUT = os.path.join(ROOT, "results", "assets")

def probe(path):
    out = subprocess.run(["ffprobe", "-v", "error", "-select_streams", "v:0",
                          "-show_entries", "stream=width,height,codec_name,duration",
                          "-of", "json", path], capture_output=True, text=True, check=True)
    return json.loads(out.stdout)["streams"][0]

def grab(t, name):
    subprocess.run(["ffmpeg", "-y", "-v", "error", "-ss", f"{t:.2f}", "-i", VIDEO,
                    "-frames:v", "1", os.path.join(OUT, name)], check=True)
    return name

def main():
    if not os.path.exists(VIDEO):
        sys.exit(f"missing {VIDEO}; run ./run.sh first")
    os.makedirs(OUT, exist_ok=True)
    info = probe(VIDEO); dur = float(info["duration"])
    print(f"video {info['codec_name']} {info['width']}x{info['height']} {dur:.1f}s")
    assert (info["width"], info["height"]) == (1280, 720), "video must be 1280x720"
    moments = {"pick": dur * .25, "carry": dur * .50, "place": dur * .85}
    res_path = os.path.join(ROOT, "results", "run_result.json")
    if os.path.exists(res_path):
        ev = json.load(open(res_path)).get("events", [])
        if ev:
            moments = {"pick": ev[0]["t"] + 1.2, "carry": dur * .55,
                       "place": min(dur - .5, ev[-1]["t"] + 4.5)}
    for name, t in moments.items():
        print(name, f"{t:.1f}s", grab(max(0.0, t), f"still_{name}.png"))
    # 1 fps contact sheet = stated sampling method for penetration check
    subprocess.run(["ffmpeg", "-y", "-v", "error", "-i", VIDEO, "-vf",
                    "fps=1,scale=320:180,tile=6x6", "-frames:v", "1",
                    os.path.join(OUT, "contact_sheet_1fps.png")], check=True)
    # short GIF around the first pick, 640px wide, 12 fps
    subprocess.run(["ffmpeg", "-y", "-v", "error", "-ss", f"{max(0.0, moments['pick']-1):.2f}",
                    "-t", "4", "-i", VIDEO, "-vf", "fps=12,scale=640:-1",
                    os.path.join(OUT, "pick_clip.gif")], check=True)
    for f in sorted(os.listdir(OUT)):
        print(f, os.path.getsize(os.path.join(OUT, f)))

if __name__ == "__main__":
    main()
