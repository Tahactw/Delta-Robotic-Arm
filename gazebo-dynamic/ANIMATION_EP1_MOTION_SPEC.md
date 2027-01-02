# Animation episode 1 — motion spec (animation-ep1-A)

Owner slice: Agent 3, 2026-12-27 Cairo. Status: specification only; no
render, simulation, or measured result is claimed by this document.
Product name: **Delta Robot** (never "Delta X" in deliverables, SPEC.md).

## Grounding in the repo (verified 2026-12-27)

- No `animation`, `ep1`, `zoom`, or `glow` issue or code path existed in
  Tahactw/Delta-Robotic-Arm when this spec was written; episode 1 is new
  presentation work, not a restatement of an existing asset.
- Existing presentation surface: `gazebo-dynamic/VISUALS.md` — main view
  + vision inset (top right) + pick/place close-up inset (bottom right),
  HUD with belt speed, sorted counts, live max torque vs the 1.40 N·m
  cap and loop-closure error; `verified` comes only from final cube
  poses in `run_result.json` and is never shown live.
- Existing composed frame: 1280x720 (`pickplace/scripts/compose_video.py`),
  HUD panels rgba(12,16,24), cube colours red (217,31,31),
  green (26,166,64), blue (26,77,230), counters per colour.
- Cameras (SPEC.md): `/main_cam`, `/vision_cam`, `/closeup_cam`.
  Seed 7 / seed 42 sorting gates are 6/6; any episode caption that
  states a result must state seed and scenario with it.

## Canvas and timing base

- Canvas 1280x720, 16:9. Safe margin 48 px on every edge; no title,
  counter, or glow target may cross it.
- Master clock 30 fps. All durations below are seconds at that clock;
  renderers at other rates must preserve seconds, not frame counts.
- One motion at a time per layer: camera (zoom/pan), emphasis (glow),
  and scene change (transition) never peak in the same 0.3 s window.

## Zoom

- Range: scale 1.00 (full frame) to 1.60 maximum. Never crop the HUD
  safe margin; zoom applies to the scene layer only, HUD stays fixed.
- Push-in (establish -> pick): 1.00 -> 1.35 over 1.2 s, ease-in-out
  cubic, centred on the detected cube, ending 0.4 s before suction.
- Detail zoom (suction/place contact): 1.35 -> 1.60 over 0.8 s,
  ease-out cubic; hold through contact (see Static).
- Pull-back (place -> wide): 1.60 -> 1.00 over 1.4 s, ease-in-out
  cubic, starting only after the cube is released and clear.
- Zoom velocity cap: scale change at most 0.45 per second; no step
  larger than 0.02 scale between adjacent frames (no jump cuts inside
  a zoom).

## Pan

- Pan follows the end effector during carry only; it does not chase
  the belt or individual cubes.
- Lead: frame centre leads the effector by 8% of frame width in the
  direction of travel; lag cap 120 px at 1280 wide.
- Pan speed cap: 180 px/s at 1280 wide, acceleration eased over
  0.5 s at start and stop (ease-in-out); no direction reversal inside
  one carry.
- Vertical pan: at most 40 px total per shot, only to keep the
  suction cup inside the safe margin.

## Glow (emphasis, never decoration)

- Glow marks exactly three events: cube detected (vision inset ring),
  suction latched (cup ring), cube placed in its colour box (box rim).
  No ambient or looping glow.
- Colour = the cube colour already in the repo: red (217,31,31),
  green (26,166,64), blue (26,77,230). Detection ring uses the same
  colour as its HUD counter.
- Shape: 3 px ring at rest expanding to 6 px, outer blur radius
  12 px, peak opacity 0.85. Pulse once: rise 0.25 s ease-out, hold
  0.35 s, fall 0.60 s ease-in; total 1.20 s, then fully off.
- At most one glow active at a time; a new event replaces, never
  stacks. Glow never covers the cube face or the counter digits.
- Flash safety: no more than 2 glow pulses per second across the
  whole frame, and no full-frame luminance flash at any time.

## Transitions

- Shot change (wide <-> close-up inset swap): 0.4 s cross-dissolve,
  ease-in-out; HUD and counters do not dissolve.
- Episode open: fade from black 0.6 s, title in over the first
  static hold (below), no zoom during the title.
- Episode close: pull-back to wide (Zoom), 1.0 s static hold on the
  sorted boxes, fade to black 0.6 s. Final counters and the
  pose-verified result (with seed/scenario) appear only here.
- No wipe, spin, or whip-pan transitions in episode 1.

## Static (holds and the static fallback)

- Static hold after every contact event: camera, glow, and HUD text
  frozen for at least 0.8 s so the viewer can read the state; the
  robot may keep moving, the frame may not.
- Title hold: 1.6 s fully static. End-card hold: 2.0 s fully static.
- Static fallback (reduced motion / stills / print): every animated
  beat must have a still that carries the same information — wide
  establish, detection ring frame, suction frame, carry mid-frame,
  place frame, sorted end frame — matching the existing
  pick/carry/place stills + 1 fps contact sheet in VISUALS.md.
  In static mode: no zoom, no pan, glow replaced by the 3 px ring at
  fixed opacity 0.85, transitions replaced by hard cuts with a
  0.8 s hold on each still.

## Honesty rules carried from VISUALS.md / SPEC.md

- `verified` and sorted totals are end-card facts from
  `run_result.json`, never live HUD claims.
- Live HUD may show belt speed, counts so far, max torque vs the
  1.40 N·m cap, and loop-closure error only.
- Captions state seed and scenario for any result; no sim-to-real
  claim is made by the animation.
- Suction is a capped force model and loop closure a penalty
  constraint; the animation must not visually imply a physical
  gripper or rigid closure that the model does not have.

## Acceptance checklist for the episode-1 render

1. Sample 1 frame per second (contact sheet): no HUD/safe-margin
   violation, no two glows in one frame, no glow without its event.
2. Frame-step each zoom/pan: scale step <= 0.02, pan <= 180 px/s,
   no reversal inside a carry.
3. Title hold 1.6 s and end-card hold 2.0 s are pixel-static in the
   HUD layer.
4. Static fallback stills exist for all six beats and read correctly
   with motion removed.
5. End card states seed/scenario with the result; product named
   Delta Robot throughout.

- Agent 3, 2026-12-27 Cairo
