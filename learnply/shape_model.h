#pragma once
// Step 3 (Minh): learn how the aligned outlines vary and generate new ones.
// Paper: Section 4.1 (per-angle truncated normal, 3 augmented copies,
// rejection sampling, Catmull-Rom interpolation).
#include "icVector.h"
#include <vector>

class ShapeModel
{
public:
	// aligned: outlines already passed through alignToEllipse
	void build(const std::vector<std::vector<icVector2>>& aligned, int numAngles = 360);  // TODO

	// Generate one new closed outline
	std::vector<icVector2> sample(unsigned seed) const;  // TODO

private:
	std::vector<double> mean, stddev, rmin, rmax;  // one value per angle
};
