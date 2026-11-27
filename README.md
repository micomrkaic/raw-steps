# raw-steps

Develop Bayer raw files (NEF, ORF, ...) in GNU Octave. Three entry points
over one pipeline:

- **`raw_develop`** gives the finished image.
- **`raw_batch`** does that for a whole folder.
- **`raw_steps`** shows the image after every step of the way there: decode,
  orientation, black level, hot pixels, white balance, highlights, colour
  fringes, demosaic, noise reduction, lens corrections, colour matrix, tone,
  film LUT, sharpening, output.

```octave
img = raw_develop('samples/AAA_2641.NEF');                        % full size, 8-bit sRGB
raw_develop('samples/PB200163.ORF', 'lut', 'tests/luts/warm_print.cube', 'save', 'cat.jpg')
raw_develop('x.NEF', 'ev', 0.5, 'wb', 'grey', 'lut', 'film.cube', 'lutmix', 0.7)   % writes x.jpg
raw_develop('x.NEF', 'bits', 16, 'save', 'x.tif')                 % 16-bit TIFF for further editing

raw_batch('shots')                                                % every raw file -> shots/developed/*.jpg
raw_batch('shots/*.NEF', 'out', 'lut', 'film.cube', 'format', 'png')

raw_steps('samples/AAA_2641.NEF')                                 % page opens in the browser
raw_steps('samples/PB200163.ORF', 'lut', 'tests/luts/bw_contrast.cube')
raw_steps('x.NEF', 'roi', [1800 2600 500 700])                    % every step as a 1:1 crop
[out, S] = raw_steps('x.NEF', 'mode', 'none');                    % the result and the steps

help raw_develop        % all developing options
help raw_batch          % folders, wildcards, lists
help raw_steps          % the display options
```

The same options give the same image from both. One default differs:
`raw_develop` demosaics at full size (`'edge'`), `raw_steps` at half size
(`'half'`) to keep its previews quick.

A 24 MP frame takes about 22 seconds at full size and 8 at half size (four
cores of a cloud machine, JPEG written); without lens corrections, 16.

`raw_steps` writes its page to `<name>_steps/index.html` in the current folder.
Hold the mouse button on an image (or press and hold on a phone) to see the
previous step.

## Requirements

- GNU Octave 8 or later. The code uses Octave-only syntax and does not run in MATLAB.
- Optional: **exiftool** (`apt install libimage-exiftool-perl` or
  `brew install exiftool`). With it, saved files carry the camera, lens, date
  and exposure from the raw file, and lenses are named well enough to find
  their correction profiles.
- Optional: the **lensfun database** (`apt install liblensfun-data-v1` or
  `brew install lensfun`), for lens corrections. Only its data files are
  read; the library itself is not needed.
- A raw decoder on the PATH, one of:
  - **LibRaw's command-line tools** (`unprocessed_raw`, `raw-identify`):
    `apt install libraw-bin` or `brew install libraw`. Preferred: knows recent
    cameras and reports white balance and the colour matrix.
  - **dcraw** 9.x: `apt install dcraw` or `brew install dcraw`. Fallback only.
    It dates from 2018, fails on newer cameras (the OM-5 for one) and gives no
    colour matrix, so colours stay unsaturated unless you pass `'M'`.

## Files

| File | What it does |
|---|---|
| `raw_develop.m` | The pipeline: raw file in, sRGB image out. |
| `raw_steps.m` | Calls `raw_develop`, keeps a preview of every step, builds the HTML page. |
| `raw_batch.m` | Calls `raw_develop` for every file of a folder, wildcard or list. |
| `raw_read.m` | Reads the mosaic and what the file says about it: colour pattern, black and white level, as-shot white balance, colour matrix, orientation, lens and exposure. |
| `raw_noise.m` | Measures the sensor noise of a frame from the frame itself. Hot-pixel removal and noise reduction both use it. |
| `raw_dehot.m` | Hot-pixel removal: two tests plus an "is it isolated?" check. |
| `raw_lens.m` | Lens corrections from the lensfun database: colour fringes, vignetting, distortion. |
| `raw_highlights.m` | Estimates what clipped pixels would have read from the colours beside them that did not clip. |
| `experimental/raw_dehot_edges.m` | Extension of `raw_dehot` for hot pixels right beside edges. Kept out of the main folder: nothing uses it unless you ask, see below. |
| `tests/raw_test.m` | Regression test, about two minutes. |
| `tests/luts/` | Two made-up example LUTs. |
| `tests/hotbench/` | Simulated frames for scoring hot-pixel detectors. |
| `tests/nrbench/` | Scores noise reduction: a clean frame plus simulated noise, compared with the clean frame. |
| `samples/` | Not in the repository. Put your own raw files and `.cube` LUTs here; `tests/raw_test.m` runs extra checks when it finds `AAA_2641.NEF`, `PB200163.ORF` and `kodak_portra_400.cube` in it. |

## What has been checked, and on what

Two real raw files, a Nikon D610 NEF (ISO 3200) and an OM System OM-5 ORF
(ISO 400), and one real film LUT, Kodak Portra 400 from G'MIC (13^3).

- Both files decode through LibRaw and develop to natural-looking images.
- The NEF mosaic is bit-identical through LibRaw and through dcraw.
- Hot pixels: 5 replaced in the NEF, 10 in the ORF. Eight of the ORF's ten are
  blue-site pixels in the sensor's very last row that read like green ones; the
  camera's own JPEG crops that row away.
- Nothing else in either frame stands 1.25x and 8 noise sigmas above its
  same-colour neighbours.
- The Portra LUT gives the expected look on both: lifted shadows, softer
  contrast, gentler colour.
- `raw_develop` and `raw_steps` give identical images for identical options.
- Orientation: copies of both files re-tagged as shot on the side come out
  turned, the same way round as from LibRaw's own developer, and otherwise
  identical to the unturned picture (within 1 level out of 255).

Everything else rests on made-up images. Not checked on real files: a picture
actually taken in portrait orientation (both samples were shot level; the
check above uses re-tagged copies), cameras with a per-colour black level,
really overexposed highlights (both frames are dark; highlight recovery was
checked on them with the exposure raised artificially), long exposures with
many hot pixels, and Windows.

## Output files and batches

`'save', 'name.jpg'` (quality 92), `.png` or `.tif`. `'bits', 16` gives 16 bits
per colour in a TIFF or PNG, for pictures that will be edited further: 8 bits
are enough to look at, but stretching the tones of an 8-bit file later shows
steps in skies and other smooth gradients.

Saved files say that their colours are sRGB. A PNG gets that written in
directly. JPEG and TIFF keep it in EXIF, which needs exiftool; with exiftool
the camera, lens, date, exposure time, aperture, ISO and focal length are
copied from the raw file too. Without it, JPEG and TIFF are left unmarked,
which nearly all software reads as sRGB anyway.

`raw_batch(source, folder, options...)` develops many files with the same
options. The source is a folder, a wildcard or a list of names. A file that
fails is reported and the run goes on; `'overwrite', false` skips files whose
result is there already, so a stopped run can be picked up again.

## Orientation

A raw file stores the frame as the sensor sat, plus a note saying how the
camera was held. The second step, "Orientation", turns the mosaic upright, and
its colour pattern with it (a quarter turn makes RGGB into GRBG or GBRG), so
every later step and the result are upright. The same picture developed turned
or unturned differs by rounding only.

`'rotate'` chooses: `'auto'` (default, as the camera recorded), `'none'`, or
`90`, `180`, `270` degrees clockwise. The camera's note is read through LibRaw's
tools. With dcraw or TIFF input it is not known and the frame is left as it is;
the step says so, and `'rotate', 90` or `270` turns it by hand.

In `raw_steps`, `'roi'` and `'detail'` count pixels in the upright frame; step 1
shows the same patch as the sensor recorded it.

## Highlights

A sensor pixel that received too much light reads its maximum, which only
says "at least this much". After white balance the three colours reach that
maximum at different levels, green first under most light, so in a bright
area green is often clipped while red and blue still hold detail.

`'highlights', 'recover'` (default) raises each clipped value to the mean of
the other two colours at that spot, where that is higher. A white cloud keeps
its shading; a spot where everything clipped becomes plain white; a clipped
colour that is already the brightest of the three (a red lamp) is left alone;
unclipped pixels are never touched. The recovered range then rolls off
smoothly into white in the "Exposure + tone" step.

`'highlights', 'clip'` cuts every colour at the level where the first one
clips. That is the simple cure for pink highlights, but it makes partly
clipped areas flat, and it also cuts bright colours that never clipped, which
shifts their hue (orange turns yellow).

Checked on the two sample frames with the exposure raised 4x and 8x
artificially, so that what was really there is known:

| Pixels | Error with `'clip'` | Error with `'recover'` |
|---|---|---|
| clipped, but not all colours at that spot (0.7 to 6% of the frame) | 21% | 6 to 8% |
| not clipped, but above the cut (0.5 to 5%) | 15 to 17% | 0 |
| all colours clipped (up to 1%) | 60% | 22% |

A strongly coloured area with one colour blown far beyond its limit (a deep
orange sunset with red clipped) cannot be recovered this way and stays as
clipped. A really overexposed frame has not been tried.

## Lens corrections

`'lens', 'auto'` (default) corrects three things a lens does to a picture,
when the file names its lens and the [lensfun](https://lensfun.github.io)
database has a profile for it:

- **colour fringes**: red and blue drawn slightly larger or smaller than
  green, which shows as coloured edges towards the corners. Corrected on the
  sensor mosaic, before demosaicing (step "Colour fringes").
- **vignetting**: corners darker than the centre. Corrected in linear light,
  before exposure is set (step "Lens").
- **distortion**: straight lines bent. Corrected in the same step; the picture
  is enlarged just enough to leave no empty border.

When something is missing (no lensfun database, a lens the file does not
name, a lens without a profile), the steps say so and change nothing.
`'lens', 'off'` turns it all off; `'lens', 'Nikon AF-S Nikkor 50mm f/1.4G'`
picks a profile by name; `'focal'` and `'aperture'` supply what a manual lens
does not record. Naming the lens mostly needs exiftool: LibRaw alone reports
Olympus lens names but not Nikon's.

Each correction can be left out on its own: `'fringes', false`,
`'vignetting', false`, `'distortion', false`. A profile describes a typical
copy of a lens, and yours may differ; see the red fringes on the OM-5 frame
below.

**The same file develops differently on a machine with the database than on
one without.** `info.lens` and the step captions say what was done.

Checked on the two sample frames (Nikkor AF-S 50mm f/1.4G on a D610; M.Zuiko
14-42mm II R at 22 mm on an OM-5):

- **Distortion**: the OM-5 stores a preview in its raw file that the camera
  has already corrected. Lined up against it, the uncorrected picture is off
  by 2.4 pixels on average and 7.6 at the corners (in quarter-size pixels),
  in the pattern of barrel distortion; the corrected one by 0.35.
- **Vignetting**: on the OM-5 frame, an evenly lit carpet that fell from
  level 189 mid-frame to 155 at the edge comes out at 194 and 188.
- **Colour fringes**: measured as the distance of red and blue detail from
  green, near the edge of the frame. OM-5: blue 0.8 pixels before, 0.4 after;
  red had none and gets 0.3 the other way, so this copy of the lens differs a
  little from the one the profile was made with. D610: red 1.4 before, 0.1
  after; blue 1.9 before, 0.8 after, but from few measurable spots.

Not checked against lensfun's own output. Differences from it that I know of:
values between calibrated focal lengths are interpolated linearly, and the
lens is taken to be centred on the picture. The two steps take about 7 seconds
on a 24 MP frame.

## Demosaicing

Each sensor pixel records one colour; demosaicing fills in the other two.
`'demosaic'` chooses how:

| Mode | What it does | Result |
|---|---|---|
| `'edge'` | Green is filled in along the direction in which the picture changes least, with fine detail borrowed from the red or blue pixel underneath; red and blue then follow green (Hamilton and Adams' method, with soft direction weights and a clamp). | Full size. Default of `raw_develop`. |
| `'bilinear'` | Each missing colour is the average of its nearest neighbours of that colour. | Full size, softer, coloured fringes on fine detail. |
| `'half'` | Each 2x2 block becomes one pixel; nothing is interpolated. | Half size, fast. Default of `raw_steps`. |

Measured against a known answer (PSNR in dB, higher is better):

| Test | `'bilinear'` | `'edge'` |
|---|---|---|
| Sharp grey slanted edges | 34.4 | 48.7 |
| Fine grey texture | 21.4 | 25.6 |
| OM-5 frame reduced to quarter size (sharp, clean) | 33.9 | 37.4 |
| OM-5 frame at half size | 35.1 | 35.6 |
| D610 frame at half size (ISO 3200, soft) | 32.0 | 31.8 |
| Sharp edges between red and cyan | 35.1 | 32.5 |

So `'edge'` is a clear gain on sharp, clean pictures and none on soft, noisy
ones. Two things to know:

- **It shows more grain at high ISO.** Bilinear's averaging hides noise; on the
  ISO 3200 sample, grain in a smooth patch goes from 8.0 to 9.2 levels. A little
  luma noise reduction, `'nr', [3 0.8]`, brings it to 7.6.
- **It is worse where colours move in opposite directions**, such as a red
  object against cyan, because it assumes the colours rise and fall together.

## Noise reduction

`'nr', [colour brightness]`, default `[1 1]`; one number sets both, `0` turns
the step off.

The numbers are strengths, not blur widths. The sensor noise is measured in
the frame itself (`raw_noise.m`: how much do neighbouring pixels of one colour
differ in the smoothest parts, at each brightness?). The picture is then split
into brightness and colour, and each is smoothed only where it varies by no
more than that noise explains. An edge or a texture that stands above the
noise is kept. So one setting suits a clean ISO 100 frame, which is hardly
touched, and a grainy ISO 6400 one. The step's caption reports the noise it
measured.

Measured on the two sample frames, reduced to quarter size to make them clean,
with noise added as a Nikon D610 makes it at four ISO settings. PSNR in dB
against the clean picture, higher is better:

| Setting | ISO 200 | ISO 800 | ISO 3200 | ISO 12800 |
|---|---|---|---|---|
| `'nr', 0` | 40.2 | 34.2 | 28.2 | 22.0 |
| before: colour blurred 3 px wide, brightness untouched | 39.5 | 35.6 | 30.4 | 24.6 |
| `'nr', [1 0.5]` | 40.3 | 37.3 | 33.0 | 27.5 |
| `'nr', [1 1]` (default) | 39.4 | 37.6 | 34.6 | 30.6 |
| `'nr', [2 2]` | 36.9 | 35.7 | 33.5 | 31.4 |

`tests/nrbench/nrbench.m` reproduces the table from any raw file. Things to
know:

- **The test is harsher than real pictures.** A frame reduced to quarter size
  is far sharper per pixel than a real one, so smoothing costs more here, and
  the noise measurement takes some of that fine texture for noise. That is
  where the 0.8 dB loss at ISO 200 comes from. On the real ISO 3200 sample the
  default clears the grain from smooth areas and keeps the fur.
- **`[1 0.5]` keeps some grain**, if the default looks too clean.
- **Colour can spread** up to four pixels across an edge between two colours
  of the same brightness. Edges with a brightness step are kept.
- It takes 5 to 6 seconds on a 24 MP frame at full size, about 1 second at
  half size.

## Hot pixels

`'hot', [ratio ratio2]`, default `[3 1.25]`; `'hot', 0` turns the step off.

A pixel is replaced when it is brighter than `ratio` x all 8 same-colour
neighbours, or brighter than `ratio2` x them and far above the sensor noise, and
in either case the 8 pixels touching it are undisturbed. That last check is what
keeps stars, highlights and small details: a lens spreads real light over the
neighbouring pixels, a hot pixel does not.

Known limits:

- Hot pixels right beside a sharp edge are often missed.
- A tiny, strongly coloured detail that changes only one colour channel cannot
  be told from a hot pixel.
- Two hot pixels touching each other are both left alone.
- In the outermost 4 rows and columns only the first test runs.

`'hotedges', true` switches to `experimental/raw_dehot_edges.m`, which adds about
300 lines of tests for the first of those limits. On simulated frames it finds clearly more
hot pixels beside edges, at the price of removing a few more coloured point
lights. On the two real files it changes the same pixels as the default apart
from the eight in the ORF's last row, which only the default reaches. So there
is no real-data evidence yet that it is worth its complexity, and it sits in
`experimental/` until a real frame shows otherwise: a long exposure with many
hot pixels would be the test. If you tune either
detector, use real files first and `tests/hotbench` second: the simulated bench
was useful for catching blunders and misleading whenever it stood in for real
photographs.

## Film LUTs

`'lut', 'file.cube'` applies a 3-D LUT in the `.cube` format (G'MIC film LUTs,
Resolve exports) after exposure, on sRGB-encoded values, as an extra step
"Film LUT" between "Exposure + tone" and "Lens geometry". `'lutmix', 0..1` sets
its strength. With a LUT the built-in S-curve is switched off unless you pass
`'contrast'` yourself, because the LUT brings its own curve. Black-and-white
LUTs are recognised and reported as such.

Colours between the LUT's grid points are filled in from the 8 grid points
around them (trilinear). `'lutinterp', 'tetrahedral'` uses 4 of them instead,
as DaVinci Resolve and OpenColorIO can; choose it to match a LUT that was made
with that setting. Neither is better in general. On a known colour change
sampled into a 13^3 LUT, tetrahedral was 15% closer on colours (1.4 against
1.7 levels) and a little further off on greys (0.6 against 0.4). On the Portra
LUT the two differ by half a level on average, 8 at most.

`tests/luts/` holds two made-up examples, `warm_print.cube` and
`bw_contrast.cube`.

## Tests

GitHub runs the test on every push (`.github/workflows/test.yml`), on Ubuntu
24.04 with Octave 8.4, without the sample files.

Without `samples/` the test runs its 83 checks on made-up data; with the three
sample files it runs all 108 (four of them need `exiftool`).

```octave
cd tests
raw_test                 % 108 checks; uses ../samples when present
```

```octave
cd tests/hotbench
hotbench_gen             % once: writes bench.mat (about 450 MB)
hotbench_run(@(m) raw_dehot_edges(m, 3, 1.25))      % against raw_dehot
```

## Authors

Mico Mrkaic and Claude.

## Licence

GNU General Public License v3.0. See `LICENSE`.
