#pragma once
// Step 2 (Minh): all traced virions together, in nanometers, fitted and aligned.
// Reads every <image>_outlines.txt from Step 1, converts to nm (y up),
// resamples each outline evenly, fits an ellipse (ellipse_fit.h) and moves the
// outline and its spikes into the canonical frame (center at 0, major axis on +x).
#include "ellipse_fit.h"
#include "shape_model.h"
#include "icVector.h"
#include <cstdio>
#include <string>
#include <vector>

struct TracedVirion
{
	std::string name;                  // e.g. ke2020_fig1b_1 (#2 if an image has several)
	double nmPerPixel = 0.0;
	int tracedPoints = 0;              // clicked points before resampling
	std::vector<icVector2> outline;    // nm, y up, resampled evenly
	std::vector<icVector2> spikes;     // nm, y up
	EllipseFit ellipse;                   // fitted to outline, in nm
	std::vector<icVector2> alignedOutline;  // canonical frame
	std::vector<icVector2> alignedSpikes;
};

class VirionSet
{
public:
	std::vector<TracedVirion> virions;

	// Load all outline files; returns how many virions were read.
	// Outlines without a scale (nm_per_pixel = 0) are skipped.
	int load(const std::vector<std::string>& outlineFiles, int samples = 200);

	void fitAndAlign();
	void printTable(FILE* out = stdout) const;

	// Largest distance from a contour point to its ellipse center (nm), for scaling the view
	double maxRadius() const;

	// view 1: every virion in its own cell with its fitted ellipse (same nm scale)
	// view 2: all aligned outlines on top of each other
	// (cx, cy) = center of the view in world units, worldPerNm = scale
	void drawFits(double cx, double cy, double cellSize, double worldPerNm) const;
	void drawAligned(double cx, double cy, double worldPerNm) const;
};

// Step 3 drawing helpers
// Shape model: augmented inputs (light gray), min/max band (dashed gray), mean (black),
// generated outlines (colors); all centered at (cx, cy)
void drawShapeModel(const ShapeModel& model, const std::vector<std::vector<icVector2>>& generated,
	double cx, double cy, double worldPerNm);
// Outlines in a grid of cells, each centered in its cell, same nm scale
void drawContourGrid(const std::vector<std::vector<icVector2>>& contours,
	double cx, double cy, double cellSize, double worldPerNm);
