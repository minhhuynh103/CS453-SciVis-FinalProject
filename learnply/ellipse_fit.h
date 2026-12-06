#pragma once
// Step 2 (Minh): fit an ellipse to each outline and align all outlines.
// Paper: Section 4.1, Eq. 1-2 (focal-point ellipse, L2 regularizer, gradient descent).
#include "icVector.h"
#include <vector>

struct Ellipse
{
	icVector2 center;   // c_e
	double a = 0.0;     // semi-major length
	double b = 0.0;     // semi-minor length
	double theta = 0.0; // rotation angle in radians
};

// TODO: minimize Eq. 2 over the two focal points c1, c2 and a
Ellipse fitEllipse(const std::vector<icVector2>& pts, double lambda = 0.01, int iterations = 5000);

// Move the outline so the ellipse center is at the origin, then rotate by -theta
std::vector<icVector2> alignToEllipse(const std::vector<icVector2>& pts, const Ellipse& e);
