#pragma once
// Step 1 (Minh): trace virus outlines on a cryo-EM image.
// Click points around one virion in picking mode, then close the outline.
// Paper: Nguyen et al. 2021, Section 4.1 and Fig. 3.
#include "icVector.h"
#include <string>
#include <vector>

// A spike marked by hand near the outline
struct SpikeMark
{
	icVector2 pos;   // center of the spike in image coordinates
	icVector2 axis;  // main direction of the spike
};

// One traced virion
struct Outline
{
	std::vector<icVector2> points;  // outer contour, closed (last point connects to first)
	std::vector<SpikeMark> spikes;  // spikes marked near the contour
};

class OutlineSet
{
public:
	std::vector<Outline> outlines;

	void startOutline();                 // begin a new virion
	void addPoint(double x, double y);   // called on each picking click
	void closeOutline();                 // finish the current virion

	bool save(const std::string& path) const;  // TODO: plain text, one virion per block
	bool load(const std::string& path);        // TODO

	void draw() const;                   // TODO: draw each outline with drawPolyLine
};
