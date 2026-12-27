# Home by eye

Artemis II flew around the Moon in April 2026. This finds where it was using only the photos its navigation camera took: no radio, no GPS, no starting point.

**[Open it](https://emmett-smith.github.io/home-by-eye/web/)** (runs in your browser)

![The cloud of places the capsule could be, shrinking as each photo arrives](screenshots/clip.gif)

## How close did it get?

I practised on April 2 and 3, locked the method, then opened NASA's path for the other dates and scored it once.

| Photos taken (UTC) | Looking at | Distance to it | Position off by | It expected | Without new photos |
| --- | --- | ---: | ---: | ---: | ---: |
| April 3 (practice) | Earth | 186,951 km | 44 km | 228 km | |
| April 4 | Moon | 164,738 km | **763 km** | 646 km | 40,010 km |
| April 6 | Moon | 79,119 km | **97 km** | 153 km | 78,409 km |
| April 7 | Moon | 79,768 km | **173 km** | 132 km | 147,678 km |
| April 10, 00:27 | Earth | 202,440 km | **317 km** | 313 km | 343,778 km |
| April 10, 16:27 | Earth | 97,660 km | **184 km** | 248 km | 446,927 km |

- **It called the pass behind the Moon 22 hours ahead:** 6,520 km at the closest, against NASA's 6,545, and 88 seconds out.
- **It works out which world it is looking at.** I told it the first session showed Earth. After that it tries both and keeps the one gravity allows. It was right all five times.
- **It worked out the lens.** From 2,786 star sightings, the focal length is 34.98 mm, matched to 0.15 of a pixel.

![Stars matched around an overexposed Earth](screenshots/stars.jpg)

## Then I gave it ears

Volunteers at the [Dwingeloo radio telescope](https://data.camras.nl/artemis2/) in the Netherlands recorded the capsule's signal and published it. Its pitch shifts as the capsule speeds up or slows down. Photos are weak on distance and radio is strong on speed, so they cover for each other.

| | Photos alone | Photos plus radio |
| --- | ---: | ---: |
| Typical error over the whole trip | 181 km | **48 km** |
| Share of the trip inside the 95% range | 77% | **97%** |
| April 4, the weakest session | 763 km | **64 km** |
| Height of the Moon pass, predicted that morning | **25 km off** | 36 km off |
| Lowest point of the return path | 28 km too high | 16 km too low |

This version was also locked and scored once. By then I had seen the photo results, so the dates were new only for the radio. I also left out the telescope's April 8 recording by mistake. Adding it afterwards, with nothing else changed, gives 51 km instead of 48, and a lowest point 34 km too low instead of 16.

![The radio telescope listening while the cloud shrinks](screenshots/radio.jpg)

## How it works

1. **Stars say which way.** Long exposures drown Earth or the Moon in light but show stars around it. A solver matches them to a star chart with no first guess.
2. **Size says how far.** A short exposure seconds later shows the disk. I find its sunlit edge to a fraction of a pixel and fit the outline of the real, slightly flattened Earth.
3. **Gravity joins the dots.** A least squares filter finds the one path through the pull of Earth, Moon and Sun that fits every photo so far. It also tracks how unsure it is.

![Behind the Moon](screenshots/moon.jpg)

You can try step 2 yourself on a real photo:

![Measuring the Moon by hand](screenshots/measure.jpg)

## What to know

- All 15 checks on the test dates landed inside the filter's 95% range. Looking back over the whole trip with photos alone, 77% did, so those error bars are too tight.
- April 4 was weakest. The Moon was only 150 pixels wide, and its distance came out 731 km short.
- It could not aim a landing. From the last photos, the lowest point of the return path comes out 28 km too high, or 16 km too low with radio.
- Earth's air makes it look slightly too big. I set that correction on the practice days, using NASA's path.
- After the one scoring run I fixed a crash in the score script, caused by a 12 second gap in NASA's file. The method did not change.
- NASA navigated with radio tracking, and its camera work was separate. This is my method on NASA's public photos.
- Built with AI help.

## Run it

```bash
python -m venv .venv && .venv/bin/pip install numpy scipy pillow
curl -o data/hip.csv https://raw.githubusercontent.com/astronexus/HYG-Database/main/hyg/CURRENT/hygdata_v41.csv
sh data/download.sh                      # 404 raw photos, 2.1 GB
.venv/bin/python tests/test_all.py
mkdir -p scratch && .venv/bin/python solve.py      # finds the lens from stars alone
.venv/bin/python calibrate.py && .venv/bin/python attitude.py && .venv/bin/python limb.py
.venv/bin/python filter.py && .venv/bin/python score.py
mkdir -p data/radio && (cd data/radio && for d in 02 03 04 05 06 07 09; do curl -fO https://data.camras.nl/artemis2/CAMRAS_Dwingeloo_202604$d.tdm; done)
.venv/bin/python score_fused.py          # photos plus radio
```

[The rules, written before scoring](PROTOCOL.md). Photos: [NASA Planetary Data System](https://doi.org/10.17189/hzev-nq50). Path: NASA Johnson Space Center. Moon, Earth and Sun: NASA JPL Horizons. Radio: CAMRAS Dwingeloo, CC BY 4.0. Moon picture: NASA Scientific Visualization Studio. Stars: [HYG database](https://github.com/astronexus/HYG-Database), CC BY-SA 4.0.
