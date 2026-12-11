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

## Step 3: shape model (new outlines)

Keep pressing `g`: after the two Step 2 views come

3. **Shape model**: the 7 aligned outlines plus their 3 augmented copies each (gray), the smallest/largest radius at each angle (dashed), the per-angle mean (black), and 8 generated outlines (colors).
4. **Generated outlines**: the 8 generated outlines in a grid.

`j` generates 8 new outlines. `J` switches between the paper's sampling and our correlated variant.

How it works (`shape_model.cpp`): each aligned outline gets 3 augmented copies (rotated by pi, and both flipped through the x axis), so 28 contours. For each of 360 angles a ray from the origin is intersected with all 28 contours, giving a mean, standard deviation, minimum and maximum radius. A new outline samples one radius at each of 16 control angles from the normal distribution truncated to [min, max] (rejection sampling), and a closed Catmull-Rom spline through the 16 points gives a smooth outline.

The paper samples every angle independently. Our variant (`J`, correlation 0.8) gives each outline one shared size factor plus small per-angle noise: z_i = sqrt(0.8) Z + sqrt(0.2) e_i, radius = mean + sd z_i, clamped to [min, max]. Comparison printed in the console (ellipse fitted to each outline):

| | diameter (nm) | sd | b/a | roughness (nm) |
|---|---|---|---|---|
| traced (n = 7) | 94.4 | 16.3 | 0.936 | 0.94 |
| generated, paper (n = 200) | 97.7 | 2.9 | 0.825 | 3.66 |
| generated, correlated 0.8 (n = 200) | 96.5 | 12.0 | 0.899 | 2.02 |

Independent sampling averages out the overall size (sd 2.9 vs 16.3 nm) and adds bumps; the shared factor keeps the size spread and gives smoother, rounder outlines.

## Step 4: 3D virion body

Keep pressing `g`: after the Step 3 views come

5. **3D body**: the inflated virion, lit, with its outline at z = 0 (orange). Right drag rotates. It starts tilted by 60 degrees.
6. **Depth image**: the height field after the Gaussian cascade (white = 1), with the outline.

Keys in these views: `f` chooses the outline to inflate (generated #1, then each traced virion), `+` / `-` change the flatness index FI = d3/d2 (default 1.0), `y` colors the surface by height (rainbow), `Y` shows the triangle edges, `P` saves the mesh to `data/virion_body.ply` (nm, with normals). `j` makes new outlines and rebuilds the body.

How it works (`inflate.cpp`, paper Section 4.2): the outline is filled into a 256 x 256 mask (1 inside, 0 outside), blurred with Gaussians of radius 32, 16, 8, 4, 2, 1 pixels (sigma = radius / 2), multiplying by the mask after each pass. We scale the result so its peak is 1, so the body is exactly d3 thick. A sphere with 5120 nearly equal triangles (subdivided icosahedron) is projected onto z = 0, stretched radially onto the outline, and every vertex gets z = +-(d3 / 2) * depth(x, y). d1 and d2 come from the ellipse fitted to the outline; d3 = FI * d2. The console prints d1, d2, d3, EI, FI, surface area and volume.

The mesh (`TriMesh`: vertices, outward unit normals, triangles) is the input for spike placement (`spikes.h`).

## Step 5: spike inspection

Run these commands from the repository folder in a Visual Studio Developer PowerShell.

```powershell
cmake -S . -B build -A x64
cmake --build build --config Release
.\build\Release\learnply.exe
```

FreeGLUT and GLEW are bundled. To use Debug, replace `Release` in both commands after configuration. The macOS/Linux commands and dependency requirements are listed under **Build and run** above.

- Press `F1` after starting the viewer to open the **sphere baseline**. The default request is 72 spikes at a minimum base spacing of 14% of the surface radius.
- From a fresh launch, press `g` five times to build the **inflated body**, then press `F1` to inspect it with spikes. To select a different body, return to the original viewer with `F1`, use `f`, and reopen spike inspection.
- The default viewer uses the bundled `data/fun_shapes/simple_quad.ply` and `data/cryoem/paper_fig3.png`. The 3D body and real spike-mark view use the scales in `data/cryoem/images.txt` and the corresponding `*_outlines.txt` files. With a selected traced body, the histogram uses that virion's aligned marks. With the generated body or sphere, it pools the loaded outlines. The sphere can run before the outlines are loaded, with a labeled synthetic example for the mark histogram.

| Control | Action in spike inspection |
|---|---|
| `F1` | Open or close spike inspection |
| `F2` | Switch between the sphere and the built 3D body |
| `F3` / `F4` | Decrease / increase the requested spike count by 12, from 0 to 1,200 |
| `F6` / `F7` | Decrease / increase minimum spacing by 2 percentage points, from 0% to 100% of the radius |
| `F8` | Show / hide the density color map and legend |
| `F9` | Show / hide the synthetic spike glyphs |
| `F11` | Reset spike settings and the inspection camera |
| `F12` | Switch between surface patch density and the projected image-mark histogram, and show the map |
| Right drag / left drag | Rotate / pan |
| Mouse wheel or `Up` / `Down` | Zoom |
| Lowercase `r` | Reset the camera |
| Middle-click | Open the menu for the spike settings above |
| `Esc` | Exit the application |

The status line gives the placed and requested counts. An infeasible request can return fewer spikes when the placement search reaches its limit. Surface density is shown in spikes per square model unit (sphere) or spikes per square nanometer (inflated body). The projected image histogram uses marks per radian from the 2D annotations. Closing spike inspection restores the previous viewer and camera.

## Results file

Press `R` (any time after start) to write every number for the report to `data/results.txt`: the traced data (scale, points, spikes per virion), the settings, the Step 2 fit table, the Step 3 comparison, and the Step 4 body measurements for all 7 traced virions and one generated outline per sampling method (fixed seed, so the numbers repeat).

## Pipeline and code

| Step | What it does | Files | Owner |
|---|---|---|---|
| 1. Trace outlines | Click around 5-10 virions on a cryo-EM image, mark spikes | `learnply/outline.h/.cpp`, `learnply/trace_view.h/.cpp` | Minh |
| 2. Fit and align | Fit an ellipse to each outline, rotate them into the same position | `learnply/ellipse_fit.h/.cpp`, `learnply/virion_set.h/.cpp` | Minh |
| 3. Learn the shape | Per-angle statistics, sample new outlines (paper + correlated variant) | `learnply/shape_model.h/.cpp` | Minh |
| 4. Inflate to 3D | Mask + Gaussian cascade height field, inflated sphere mesh with normals | `learnply/inflate.h/.cpp` | Minh |
| 5. Place spikes | Sphere baseline, spacing and direction rules, overlap checks | `learnply/spikes.h/.cpp` | Husain |
| Viewer | Keys, picking, drawing, color maps | `learnply/learnply.cpp` | Both |

The Project 1-3 code (`project1/2/3.cpp`, `ibfv.cpp`) is still here because `learnply.cpp` uses it; we reuse its picking, contour and color-map code.

## Data

- `data/cryoem/`: cryo-EM images of SARS-CoV-2 (Ke et al., Nature 2020) and our traced outlines.
- `data/cryoem/ke2020_*.png`: seven virions from Ke et al., Nature 2020 (Fig. 1b and Extended Data Fig. 2c), the dataset we trace. See `data/cryoem/README.md` for sources and scales.
- `data/cryoem/paper_fig3.png`: test image, the cryo-EM panel of Fig. 3 in Nguyen et al. 2021 (CC BY 4.0). It already shows the paper's own annotations, so use it for testing; scale bar 50 nm = 140 px (0.357 nm/pixel).
- `data/fun_shapes/simple_quad.ply`: small test mesh to start the viewer.
- Published model for comparison: KAUST NanoVis, https://nanovis.kaust.edu.sa/sars-cov-2-virus-model
