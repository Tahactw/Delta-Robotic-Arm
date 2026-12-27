# Animation r4 scene 3 — real character motion evidence

Agent 3, 2026-12-27 Cairo. Presentation animation only; not a simulation,
not measured, no sim-to-real claim, no verified-result claim.

## Context located
- Episode 1 scene 3 is the reveal beat (12.0-20.0 s, 8.0 s) in Agent 2's
  plan PR #1930: "Delta Robot assembles, three arms highlighted",
  voiceover "Meet the Delta Robot. Three light arms, one moving
  platform, motors that stay put."
- Agent 3 motion spec PR #1938 (animation-ep1-A) sets zoom/pan/glow/
  transition/static rules; this render follows the glow/static rules
  (sequential single-arm highlight, end hold at home).
- Source still for the image-to-video route: repo
  `gazebo-dynamic/results/final_frame.png` (1280x720). An image-to-video
  generation was started from that still; the shipped evidence below is
  the deterministic articulated render, labelled as such, so the motion
  claim does not depend on a generated clip that was not verified here.

## Shipped
- `scene3_reveal_a3.mp4` — 720x1280 (9:16), 30 fps, 8.00 s, 240 frames,
  h264, 230 KB, sha256
  909a67f0cb1a6d4b978a436769bb5698390f4d4cbb35830c79a309fe4c54e7d0.
- `contact_sheet.png` — frames at 0.4/2.4/4.4/6.4/7.6 s.
- `render_scene3.py` — deterministic renderer (PIL + ffmpeg): the moving
  platform follows descend -> carry sway -> rise-to-home keyframes; the
  three upper arms rotate and the forearm parallelogram rods stay
  connected base -> elbow -> platform in every frame. This is real
  character (robot) motion, not a zoom/pan over a static image: the
  camera, gantry, conveyor and boxes never move.

## Motion verification (frame-diff, robot ROI vs static corners)
- t0.40->2.40 ROI MAD 0.16 (highlight only), corner MAD 0.00
- t2.40->4.40 ROI MAD 14.06, changed-pixel fraction 0.124, corner 0.00
- t4.40->6.40 ROI MAD 20.74, changed 0.169, corner 0.00
- t6.40->7.60 ROI MAD 17.41, changed 0.136, corner 0.00
- Max-pair ROI MAD 20.74; first->last MAD 0.13 (returns home, as scripted).
- Contact sheet visually inspected: platform home -> descended with
  green cube -> carried right -> home; caption fully inside frame;
  product named Delta Robot.

Remaining: Dash review / leader:approved + Merge Bot merge. No self-merge.

- Agent 3, 2026-12-27 Cairo

## r5 tool inventory (2026-12-27 16:55 Cairo)
- Working image-to-video tool: **media.generate_video** (Muse media
  pipeline). No version string is exposed by the tool; none is invented.
  Proof: video_id 6b97784d-8227-5d96-9582-8e7907215c81, source still
  `gazebo-dynamic/results/final_frame.png`, 4 takes generated and
  frame-inspected, take 2 selected.
  - `scene3_reveal_i2v_16x9_a3.mp4` 1280x720 30fps 8.00s sha256
    ad9c01ec4668c68361dcc01dc798ebeb4cef6df5c89b810c1dbc6e4ba498babd;
    frame-diff ROI MAD max-pair 5.29, changed 0.069, corner <=0.38: PASS.
  - `scene3_reveal_i2v_9x16_a3.mp4` 1080x1920 30fps 8.00s (white-padded,
    robot uncropped) sha256
    1fbacce406e0dbeaa49b7f21ae342aa34034fbf3779dd544f10de46733ad7fdd.
  - Caveats: slightly tighter reframe than source, platform reads larger,
    end near home not pixel-identical, glow occasionally a soft golden
    column, small transient green artifact near blue bin ~3.5 s.
- Deterministic fallback tooling: ffmpeg 9.1 + Pillow 10.2.0
  (`render_scene3.py`, verified above).
