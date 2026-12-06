#pragma once
// Step 1 (Minh): trace virus outlines on a cryo-EM image.
// Click points around one virion, close it, then mark its spikes.
// Paper: Nguyen et al. 2021, Section 4.1 and Fig. 3.
//
// All coordinates are image pixels: x right, y down, origin at the top-left.
#include "icVector.h"
#include <functional>
#include <string>
#include <vector>

// A spike marked by hand near the outline
struct SpikeMark
{
	icVector2 pos;   // center of the spike
	icVector2 axis;  // unit direction, from the outline centroid toward the spike
};

// One traced virion
struct Outline
{
	std::vector<icVector2> points;  // outer contour; the last point connects to the first
	std::vector<SpikeMark> spikes;  // spikes marked near the contour
	bool closed = false;

	icVector2 centroid() const;     // average of the contour points
	double area() const;            // shoelace formula, in pixels^2
};

class OutlineSet
{
public:
	std::vector<Outline> outlines;
	std::string imagePath;     // image these outlines were traced on
	double nmPerPixel = 0.0;   // image scale; 0 = not set

	// Editing (used by the mouse and keys in learnply.cpp)
	void addPoint(double x, double y);   // adds to the open outline, or starts a new one
	void addSpike(double x, double y);   // adds to the most recent outline
	void closeOutline();                 // closes the open outline (needs 3+ points)
	void undo(bool spike);               // removes the last point or the last spike
	void clear();

	Outline* current();                  // the most recent outline, or nullptr
	int closedCount() const;

	// Plain text file, see save() for the format
	bool save(const std::string& path) const;
	bool load(const std::string& path);

	// toWorld maps image pixels to scene coordinates; markSize is a spike mark radius in world units
	void draw(const std::function<icVector2(const icVector2&)>& toWorld, double markSize) const;

	void printSummary() const;
};
