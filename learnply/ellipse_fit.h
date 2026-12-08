#pragma once
// Step 2 (Minh): fit an ellipse to each outline and align all outlines.
// Paper: Nguyen et al. 2021, Section 4.1, Eq. 1-2.
//
// An ellipse is the set of points p with |p - c1| + |p - c2| = 2a
// (c1, c2 = focal points, a = semi-major length). We fit it by gradient descent on
//   (1/n) sum_i (|p_i - c1| + |p_i - c2| - 2a)^2 + (lambda/n)(|c1|^2 + |c2|^2 + (2a)^2)
// where the L2 term keeps the foci from running off to infinity.
#include "icVector.h"
#include <vector>

struct EllipseFit
{
	icVector2 center;    // c_e = (c1 + c2) / 2
	icVector2 c1, c2;    // focal points
	double a = 0.0;      // semi-major length
	double b = 0.0;      // semi-minor length
	double theta = 0.0;  // angle of the major axis (radians)
	double rmsError = 0.0;  // RMS of (|p - c1| + |p - c2| - 2a) / 2 over the points, same units as input
};

// Fit an ellipse to the points of one closed outline.
// Tries several starting orientations and keeps the best fit.
EllipseFit fitEllipse(const std::vector<icVector2>& pts, double lambda = 0.01, int iterations = 4000);

// Move the outline so the ellipse center is at the origin, then rotate by -theta,
// so the major axis lies along +x (the paper's canonical form).
std::vector<icVector2> alignToEllipse(const std::vector<icVector2>& pts, const EllipseFit& e);

// n points spaced evenly by arc length along a closed polygon
std::vector<icVector2> resampleClosed(const std::vector<icVector2>& pts, int n);

// n points on the ellipse, for drawing
std::vector<icVector2> ellipsePoints(const EllipseFit& e, int n);
