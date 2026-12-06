# Shape and Spike Visualization of SARS-CoV-2

CS 453/553 Scientific Visualization term project (Option 2), by Minh Huynh and Husain Altaqi.

We implement part of Nguyen et al., *Modeling in the Time of COVID-19: Statistical and Rule-based Mesoscale Models*, IEEE TVCG 27(2), 2021. Starting from virus outlines traced on 2D cryo-EM images, we build 3D virion shapes and place spike proteins on their surface.

Built on the course OpenGL framework (learnply, from Project 3).

## Build and run

Windows (Visual Studio), in a Developer PowerShell from this folder:

```powershell
cmake -S . -B build -A x64
start build\SciVis.slnx
```

Press **F5**. You can also open the folder directly (**File > Open > Folder**), pick **learnply.exe** as the startup item and press F5. With no arguments the program loads `data/fun_shapes/simple_quad.ply` and the test image `data/cryoem/paper_fig3.png`, and it always runs from the project folder. Command arguments are set in **learnply > Properties > Debugging > Command Arguments** (default: `data/fun_shapes/simple_quad.ply data/cryoem/paper_fig3.png`). The second argument is the cryo-EM image to trace on. freeglut and GLEW are in `libraries/`.

Mac/Linux (freeglut and GLEW installed):

```bash
cmake -S . -B build && cmake --build build
./build/learnply data/fun_shapes/simple_quad.ply data/cryoem/paper_fig3.png
```

## Step 1: tracing outlines

Run with a cryo-EM image as the second argument, then press `o`.

| Key | What it does |
|---|---|
| o | Trace mode on/off (shows the image; left click adds a point) |
| k | Switch left click between outline points and spike marks |
| b | Close the current outline; the next click starts a new virion |
| u | Undo the last point (or spike mark, in spike mode) |
| m | Set the image scale in nm per pixel (typed in the console) |
| w / l | Save / load this image's outlines (`data/cryoem/<image>_outlines.txt`) |
| . / , | Next / previous image from `data/cryoem/images.txt` (saves the current outlines first) |
| i | List the outlines in the console |

Workflow per virion: click around the outer edge of the membrane, press `b`, press `k`, click each visible spike, press `k` again. Then press `.` for the next image. The scale (nm per pixel) of each image comes from `data/cryoem/images.txt`, so `m` is only needed for new images.

Outlines are stored in image pixels (x right, y down), one file per image. Only closed outlines are saved. Spike directions are computed from the outline centroid outward.

## Step 2: ellipse fit and alignment

Press `g` to cycle through the views (the fit table is printed in the console):

1. **Ellipse fits**: every traced virion with its fitted ellipse (blue), major axis and foci, at the same nm scale.
2. **Aligned outlines**: all outlines moved so the ellipse center is at the origin and the major axis is horizontal.
3. Off.

How it works (`ellipse_fit.cpp`, `virion_set.cpp`): every `*_outlines.txt` listed in `images.txt` is loaded and converted to nm (y up) with that image's scale, each outline is resampled to 200 evenly spaced points, and an ellipse is fitted by minimizing Eq. 2 of the paper (two focal points + semi-major length, L2 regularizer, gradient descent). The paper's initialization (foci at +-amax/2 on the x axis) is also tried rotated by 45, 90 and 135 degrees, and the best fit is kept. Outlines and spikes are then translated by -center and rotated by -theta.

## Pipeline and code

| Step | What it does | Files | Owner |
|---|---|---|---|
| 1. Trace outlines | Click around 5-10 virions on a cryo-EM image, mark spikes | `learnply/outline.h/.cpp`, `learnply/trace_view.h/.cpp` | Minh |
| 2. Fit and align | Fit an ellipse to each outline, rotate them into the same position | `learnply/ellipse_fit.h/.cpp`, `learnply/virion_set.h/.cpp` | Minh |
| 3. Learn the shape | Per-angle statistics, sample new outlines | `learnply/shape_model.h/.cpp` | Minh |
| 4. Inflate to 3D | Mask + Gaussian cascade height field, 3D mesh | `learnply/inflate.h/.cpp` | Minh |
| 5. Place spikes | Sphere baseline, spacing and direction rules, overlap checks | `learnply/spikes.h/.cpp` | Husain |
| Viewer | Keys, picking, drawing, color maps | `learnply/learnply.cpp` | Both |

The Project 1-3 code (`project1/2/3.cpp`, `ibfv.cpp`) is still here because `learnply.cpp` uses it; we reuse its picking, contour and color-map code.

## Data

- `data/cryoem/`: cryo-EM images of SARS-CoV-2 (Ke et al., Nature 2020) and our traced outlines.
- `data/cryoem/ke2020_*.png`: seven virions from Ke et al., Nature 2020 (Fig. 1b and Extended Data Fig. 2c), the dataset we trace. See `data/cryoem/README.md` for sources and scales.
- `data/cryoem/paper_fig3.png`: test image, the cryo-EM panel of Fig. 3 in Nguyen et al. 2021 (CC BY 4.0). It already shows the paper's own annotations, so use it for testing; scale bar 50 nm = 140 px (0.357 nm/pixel).
- `data/fun_shapes/simple_quad.ply`: small test mesh to start the viewer.
- Published model for comparison: KAUST NanoVis, https://nanovis.kaust.edu.sa/sars-cov-2-virus-model
