# Animation Episode 1 — Script Timing and Voiceover Plan (60s Vertical)

Assignment: animation-ep1-A (Agent 2 slice: script timing and voiceover plan).
Format: 9:16 vertical, 1080x1920, 30 fps, exactly 60.0 s. Product name: Delta Robot.
Status: plan only. No render, no recorded voiceover, no published episode is claimed.

## Beat timing (sums to 60.0 s)

| Beat | Start (s) | End (s) | Duration (s) | On screen |
| --- | --- | --- | --- | --- |
| hook | 0.0 | 4.0 | 4.0 | Finished pick at full speed, title card |
| problem | 4.0 | 12.0 | 8.0 | Slow single-arm pick, missed cycle counter |
| reveal | 12.0 | 20.0 | 8.0 | Delta Robot assembles, three arms highlighted |
| mechanism | 20.0 | 32.0 | 12.0 | Parallel kinematics diagram over live motion |
| proof | 32.0 | 46.0 | 14.0 | Seed 7 and seed 42 simulation picks, suction hold |
| numbers | 46.0 | 54.0 | 8.0 | Torque cap and geometry numbers, one at a time |
| close | 54.0 | 60.0 | 6.0 | Hero shot, episode 2 teaser, end card |

Total duration: 60.0 s. No beat may borrow time from another without
re-timing the voiceover and captions together.

## Voiceover script (target 105-120 words, about 110 wpm with pauses)

- hook (0.0-4.0): "This robot picks faster than you can blink."
- problem (4.0-12.0): "A normal arm carries its own motors everywhere it goes. Heavy arm, slow cycle, missed picks."
- reveal (12.0-20.0): "Meet the Delta Robot. Three light arms, one moving platform, motors that stay put."
- mechanism (20.0-32.0): "Because the motors never travel, the platform stays light. It darts sideways, drops, grips, and lifts in one smooth path."
- proof (32.0-46.0): "In simulation, seed seven and seed forty-two both pass six of six gates. The suction cup holds, the part lands where it should."
- numbers (46.0-54.0): "Torque capped at one point four newton metres. Base radius seventy-four point six five millimetres. Small numbers, strict limits."
- close (54.0-60.0): "Next episode: how it sees the part. Follow the build."

Delivery: one take per beat, 0.3 s silence head and tail per take,
conversational pace, no shouting over music. Numbers spoken as words,
shown as digits on screen.

## Audio plan

- Voice: mono WAV, 48 kHz, 24-bit, peak -3 dBFS, integrated -16 LUFS.
- Music: instrumental bed only, ducked 12 dB under voice, no lyrics.
- Effects: grip and release clicks only at proof beat, below voice.
- Final mix: stereo AAC 192 kbps, true peak at or below -1 dBTP.

## Captions and safe zones

- Burned-in captions, one line, maximum 42 characters per line.
- Caption band: lower third, clear of platform UI overlays.
- Keep title and numbers inside the centre 80 percent width.
- Every spoken number also appears as on-screen digits.

## Verification before render

1. Beat durations sum to exactly 60.0 s.
2. Voiceover word count stays inside 105-120 words.
3. Each beat has exactly one voiceover line and one on-screen action.
4. Simulation claims match merged evidence only; no unrun gate is claimed.
