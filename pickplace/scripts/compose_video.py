#!/usr/bin/env python3
"""Compose presentation video: main view + vision inset with detection
overlays + HUD (title, status, per-color counters)."""
import json, os, sys
from PIL import Image, ImageDraw, ImageFont

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
summary = json.load(open(os.path.join(ROOT, "run_summary.json")))
OUT = os.path.join(ROOT, "frames", "composed")
os.makedirs(OUT, exist_ok=True)
for f in os.listdir(OUT):
    os.remove(os.path.join(OUT, f))

def font(size, bold=False):
    names = ["/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf" if bold
             else "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"]
    for n in names:
        if os.path.exists(n):
            return ImageFont.truetype(n, size)
    return ImageFont.load_default()

F_TITLE, F_STAT, F_SMALL = font(30, True), font(24, True), font(19)
COLORS = {"red": (217, 31, 31), "green": (26, 166, 64), "blue": (26, 77, 230)}
events = summary["events"]
vision = summary["vision_log"]

def status_at(t):
    s = "Delta Robot pick & place"
    for et, text in events:
        if et <= t:
            s = text
    return s

def counters_at(t):
    c = {"red": 0, "green": 0, "blue": 0}
    for r in summary["results"]:
        if r["t"] <= t:
            c[r["color"]] += 1
    return c

def vision_at(t):
    best = None
    for v in vision:
        if v["t"] <= t:
            best = v
        else:
            break
    return best

frames = summary["main_frames"]
for i, (t, path) in enumerate(frames):
    img = Image.open(path).convert("RGB").resize((1280, 720))
    d = ImageDraw.Draw(img, "RGBA")
    W, H = img.size
    # top bar
    d.rectangle([0, 0, W, 58], fill=(12, 16, 24, 215))
    d.text((22, 12), "Delta Robot — Vision-Guided Pick & Place", font=F_TITLE,
           fill=(255, 255, 255))
    d.text((W - 150, 16), f"t = {t:5.1f} s", font=F_STAT, fill=(160, 200, 255))
    # status bar bottom-left
    d.rectangle([0, H - 52, 760, H], fill=(12, 16, 24, 205))
    d.text((22, H - 40), status_at(t), font=F_STAT, fill=(255, 220, 130))
    # counters top-right under bar
    c = counters_at(t)
    x = W - 330
    d.rectangle([x - 14, 68, W - 14, 112], fill=(12, 16, 24, 190))
    for j, color in enumerate(("red", "green", "blue")):
        cx = x + j * 108
        d.ellipse([cx, 80, cx + 20, 100], fill=COLORS[color])
        d.text((cx + 26, 78), f"{c[color]}/2", font=F_STAT, fill=(255, 255, 255))
    # vision inset bottom-right with overlays
    v = vision_at(t)
    if v and os.path.exists(v["path"]):
        inset = Image.open(v["path"]).convert("RGB").resize((384, 288))
        idr = ImageDraw.Draw(inset)
        for det in v["dets"]:
            if abs(det["y"]) > 0.06 or det["x"] > 0.05:
                continue
            u, vv = det["u"] * 384 / 480, det["v"] * 288 / 360
            col = COLORS[det["color"]]
            idr.rectangle([u - 26, vv - 26, u + 26, vv + 26], outline=col, width=3)
            idr.line([u - 8, vv, u + 8, vv], fill=col, width=2)
            idr.line([u, vv - 8, u, vv + 8], fill=col, width=2)
            idr.text((u - 26, vv - 46),
                     f"{det['color']} ({det['x']*1000:.0f},{det['y']*1000:.0f})mm",
                     font=font(15, True), fill=col)
        ix, iy = W - 384 - 16, H - 288 - 64
        d.rectangle([ix - 4, iy - 30, ix + 388, iy + 292], fill=(12, 16, 24, 220))
        d.text((ix + 6, iy - 26), "VISION CAMERA — colour detection",
               font=font(16, True), fill=(160, 200, 255))
        img.paste(inset, (ix, iy))
    img.save(os.path.join(OUT, f"f{i:05d}.png"))
print("composed", len(frames), "frames ->", OUT)
