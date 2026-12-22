# 231 Light-years

A full-screen WebGL flight from Earth to the **planet candidate around TOI-2215**. Scroll, swipe or press Play. The automatic camera reaches the system in about a minute, explores it for another minute and leaves the view open. Sound starts off.

## Open it locally

Run these commands from this directory with Python 3.10 or newer. The first one builds a single, offline file. Open `dist/index.html` in a recent browser with hardware acceleration and WebGL 2 enabled.

```sh
python3 build.py assets dist/index.html
python3 build.py web dist/site/index.html
python3 verify.py
```

The build needs only the Python standard library. When Node.js is available the verifier also checks the JavaScript syntax, scene geometry, camera targeting and orbit projection. A lower-memory offline build is available with `python3 build.py mobile dist/mobile.html`.

## Explore

| Gesture or key | Result |
| --- | --- |
| Scroll or swipe up | Fly away from Earth. Reverse to retrace the flight. |
| Play or Space | Start the guided flight. Pause and resume anywhere. |
| Drag | Turn the view or tilt the orbital plane. |
| Tap a storm | Approach that region of the cloud deck. Tap again to pull back. |
| Scroll or pinch at the destination | Adjust the planet or orbit view. |
| Tap the star | See the shadow and the TESS light curve. Drag the shadow to change the time. |
| Tap an orbit or drag the planet along it | Set orbital phase. Play resumes motion. The default playback advances one Earth day each second. |
| 1 / 2 / 3 / 4 | Planet, orbit, transit, relative sizes. |
| P | Save a still to your device. The camera icon also appears at the destination. The photo includes credits in the PNG metadata. |
| M / F / H | Toggle the original music, fullscreen when available, or controls. |
| Home / End | Return to Earth or fly directly to the system. |

Reduced-motion mode starts with ambient movement paused. The score requires a user gesture. The visible controls can be restored with a tap or H.

## Static hosting

Use the contents of `dist/site/` as a static site. The HTML loads small textures first, then upgrades the materials in the background. Touch devices and low-memory devices use up to 4K maps. Desktop uses up to 8K. The fallback video loads only if WebGL fails to start. Hosting needs to serve these assets from the same origin. The standalone build is the easiest option for local files.

The distribution contains the application, a small brightness series, fitted shadow positions, an original score, visual assets, a fallback film and credits. It contains no research PDF, telescope files, transcripts, tracking code or outbound navigation. It can be published separately from the research repository.

## How to read the scene

TOI-2215 is a star. A possible additional planet is inferred from repeating dimming. The visualization assumes the signal is on the bright target. The travel path and the planet’s appearance are invented. The orbit is circular for illustration, and its objects are enlarged so they remain easy to select.

* **Scale** uses a candidate radius of 2.62 Earth radii. The ratio is conditional on the adopted host star.
* **Transit** uses the estimated radius ratio 0.03321 and a path about 0.249 stellar radii from the center. First to last contact takes about 3 hours and 28 minutes. The model loses about 0.128% of the star’s light at mid-transit.
* The blue dots are the 30-minute averages from the seven discovery windows. The view shows the central part of that folded series. The line is the median modeled brightness from the later joint fit. The animation uses the median sky positions from those same 62,208 draws. The dots preserve the original discovery folding and time bins. They are not instantaneous measurements of a single crossing.
* The rounded distance follows from the 14.089 milliarcsecond parallax in the research release. The flight compresses distance and time. No spacecraft flew this route.

## Reproducing the scene

The saved web assets are ready to use. `web/` contains the controls, camera, rendering pipeline and audio. The WebGL 2 programs live in `shaders/`. Each planet uses perspective ray and sphere intersections. A separate moving particle volume gives the stars parallax. The cloud deck and the interstellar dust are integrated along sight lines.

To check the data against the parent repository, run the following from its `site/` directory. The second command uses the release’s scientific Python environment with NumPy, Astropy and batman-package. It reconstructs the projected positions and brightness from the saved posterior. The script works in a read-only mode with `--check`.

```sh
python3 verify.py --release ../release/TOI-2215
python3 art/lightcurve.py ../release/TOI-2215 --check
```

`python3 tests/controls.py 640` generates a deterministic input test in `qa/`. Opening that file runs the wheel, keyboard, touch, flight, transit, orbit and return tests. It prints the result in the browser console. This harness uses a controlled clock. The interactive build uses real time.

Optional macOS production commands use Apple’s graphics frameworks, Clang, Node.js, FFmpeg, Homebrew libpng, jpeg-turbo and libtiff. The material script can fetch the credited source maps and regenerate the materials. It preserves the bundled font. The film renderer consumes the same camera and GLSL programs as the website and adds compact titles. The original audio is muxed into the film.

```sh
bash art/rebuild.sh
bash film/render.sh
bash film/fallback.sh
bash film/web-film.sh
python3 build.py web dist/site/index.html
python3 verify.py --films
```

The static build prefers a newly rendered `dist/web-film.mp4` and otherwise uses the included 720p copy. If you intentionally change the film, refresh `assets/web-film.mp4` before the film integrity check. Final encoded bytes may vary by GPU, OS and encoder.

See [material and data credits](CREDITS.md).

