#pragma once
// Step 3 (Minh): learn how the aligned outlines vary and generate new ones.
// Paper: Nguyen et al. 2021, Section 4.1 (Algorithms 1-2 in the supplement).
//
// 1. Each aligned outline gets 3 augmented copies: rotated by pi, and the
//    original and the rotated copy flipped through the x axis.
// 2. For every angle theta, a ray from the origin is intersected with all
//    contours; the distances give a normal distribution (mean, sd), truncated
//    to the smallest and largest distance seen.
// 3. A new outline: one radius per control angle by rejection sampling the
//    truncated normal, then a closed Catmull-Rom spline through those points.
#include "icVector.h"
#include <random>
#include <vector>

class ShapeModel
{
public:
	// aligned: outlines already passed through alignToEllipse (center at 0, major axis on x)
	void build(const std::vector<std::vector<icVector2>>& aligned, int numAngles = 360);
	bool empty() const { return mean.empty(); }

	// One new closed outline: controlAngles sampled radii, outPoints points on the spline.
	// correlation = 0: the paper's method, every angle sampled independently.
	// correlation > 0 (our variant): radius = mean + sd * z_i with
	//   z_i = sqrt(rho) * Z + sqrt(1 - rho) * e_i, one Z shared by the whole outline,
	//   so the size varies between outlines and the outline itself stays smooth;
	//   truncated to [min, max] by clamping.
	std::vector<icVector2> sample(std::mt19937& rng, int controlAngles = 16, int outPoints = 200,
		double correlation = 0.0) const;

	// Contours used for the statistics (inputs + augmented copies)
	const std::vector<std::vector<icVector2>>& augmented() const { return contours; }

	// Per-angle statistics as closed curves (for drawing)
	std::vector<icVector2> meanContour() const;
	std::vector<icVector2> minContour() const;
	std::vector<icVector2> maxContour() const;

	int angles() const { return (int)mean.size(); }
	double meanAt(int i) const { return mean[i]; }
	double sdAt(int i) const { return stddev[i]; }

private:
	std::vector<std::vector<icVector2>> contours;
	std::vector<double> mean, stddev, rmin, rmax;  // one value per angle

	int angleIndex(double theta) const;
	double sampleRadius(int i, std::mt19937& rng) const;
	std::vector<icVector2> curve(const std::vector<double>& r) const;
};

// Distance from the origin to the farthest crossing of a closed polygon by the ray at angle theta
// (negative if the ray misses it)
double rayDistance(const std::vector<icVector2>& contour, double theta);

// Closed Catmull-Rom spline through the points, with `perSegment` points per segment
std::vector<icVector2> catmullRomClosed(const std::vector<icVector2>& pts, int perSegment);
