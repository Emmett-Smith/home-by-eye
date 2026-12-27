# Rules set before scoring (Dec 27, 2026)

**Question.** Using only the raw photos from Artemis II's navigation camera, the time each was taken, a star catalogue, and where the Moon, Earth and Sun are, how close can I get to the capsule's true path?

**Not allowed in the method:** any radio tracking, any published position, velocity, pointing or camera calibration for the capsule.

**Answer key:** `data/nasa_path.oem`, NASA's best reconstructed path.

- **Practice photos: April 2 and 3 (UTC).** The answer key may be compared on these while building.
- **Test photos: April 4, 6, 7 and 10.** The photos may be looked at. The answer key may not be read for these dates until the method is frozen in a commit. Then it is scored once, and that score is the one reported. Any later change is reported beside it, not instead of it.
- The engine burn that sent the capsule to the Moon was late on April 2, so the trip filter starts fresh at the first April 3 photo with no starting position given.

**Scores**
1. Each photo alone: distance between the photo's position and NASA's.
2. Filter: position error at every test photo, using only photos up to that moment, and halfway through each gap between batches.
3. Honesty of the error bars: share of errors inside the stated 95% region.

**Compared with**
- Apparent size only: distance from the disk's width, direction from the brightest-pixel centre.
- Coasting: the filter's state after the April 3 photos, carried forward with gravity and no more photos.

## Settled before opening the test dates (Dec 27, 2026, answer key still closed for April 4 on)

- Only photos within 11 seconds of star photos on both sides get a direction, so only those give a full position alone. The rest give distance alone.
- The filter is solved once per photo session, not per photo. It is scored at the last photo of each session, at the moment just before each session (a pure prediction), and halfway through each gap.
- Error bars allow unknown small pushes of about 1 m/s in each gap. No burn times or sizes are used.
- Two more scores: closest pass behind the Moon (time and height) predicted from photos up to April 6 00:37, and the height of the lowest point of the return path predicted from photos up to April 10 16:27.
- Earth's visible edge (14.1 km of air plus 0.48 pixel of blur) was set on April 2 and 3. The Moon's blur (0.2 pixel) is a guess with a 0.3 pixel allowance.

# Second study: photos plus a volunteer radio telescope (rules set Dec 27, 2026, before scoring)

The photo-only score above stays as it is. This is reported beside it. By now I had seen the photo-only score on the test dates, so these dates are no longer unseen for the photo part. No radio-based path had been compared with NASA's on them.

- Added data: one-second frequency readings from the Dwingeloo telescope (CAMRAS), one kept every ten minutes. Each recording gets its own unknown constant offset. Recordings of the free-running transmitter are left out. Allowed error 1.5 Hz.
- Photo measurements, edge corrections and error allowances are not changed. One unknown push of about 1 m/s is allowed in every quiet gap of over two hours.
- Checked on April 3 only: the readings match NASA's path to 0.8 Hz.
- Scores, once: position error at the end of every photo or radio session from data up to then; share inside the 95% region; the whole trip looking back; the pass behind the Moon as predicted on April 6 after that morning's session; the lowest point of the return path.
