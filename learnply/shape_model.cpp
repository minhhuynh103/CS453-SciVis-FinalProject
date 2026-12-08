#include "shape_model.h"
#include <algorithm>
#include <cmath>

static const double kPi = 3.14159265358979323846;

double rayDistance(const std::vector<icVector2>& c, double theta)
{
	// ray: t * d, t >= 0; segment: p + s * (q - p), 0 <= s <= 1
	const double dx = std::cos(theta), dy = std::sin(theta);
	double best = -1.0;
	const size_t n = c.size();
	for (size_t i = 0; i < n; i++)
	{
		const icVector2& p = c[i];
		const icVector2& q = c[(i + 1) % n];
		double ex = q.x - p.x, ey = q.y - p.y;
		double den = dx * ey - dy * ex;  // cross(d, e)
		if (std::fabs(den) < 1e-14) continue;
		double t = (p.x * ey - p.y * ex) / den;  // cross(p, e) / cross(d, e)
		double s = (p.x * dy - p.y * dx) / den;  // cross(p, d) / cross(d, e)
		if (t >= 0.0 && s >= 0.0 && s <= 1.0)
			best = std::max(best, t);  // outermost crossing
	}
	return best;
}

void ShapeModel::build(const std::vector<std::vector<icVector2>>& aligned, int numAngles)
{
	contours.clear();
	mean.assign(numAngles, 0.0);
	stddev.assign(numAngles, 0.0);
	rmin.assign(numAngles, 1e300);
	rmax.assign(numAngles, 0.0);

	// original, rotated by pi, and both flipped through the x axis
	for (const std::vector<icVector2>& c : aligned)
	{
		std::vector<icVector2> rot, flip, rotFlip;
		for (const icVector2& p : c)
		{
			rot.push_back(icVector2(-p.x, -p.y));
			flip.push_back(icVector2(p.x, -p.y));
			rotFlip.push_back(icVector2(-p.x, p.y));
		}
		contours.push_back(c);
		contours.push_back(rot);
		contours.push_back(flip);
		contours.push_back(rotFlip);
	}

	for (int i = 0; i < numAngles; i++)
	{
		double theta = 2.0 * kPi * i / numAngles;
		double sum = 0.0, sum2 = 0.0;
		int n = 0;
		for (const std::vector<icVector2>& c : contours)
		{
			double r = rayDistance(c, theta);
			if (r < 0.0) continue;
			sum += r; sum2 += r * r; n++;
			rmin[i] = std::min(rmin[i], r);
			rmax[i] = std::max(rmax[i], r);
		}
		if (n == 0) { rmin[i] = 0.0; continue; }
		mean[i] = sum / n;
		stddev[i] = (n > 1) ? std::sqrt(std::max(0.0, (sum2 - n * mean[i] * mean[i]) / (n - 1))) : 0.0;
	}
}

int ShapeModel::angleIndex(double theta) const
{
	const int n = (int)mean.size();
	double t = std::fmod(theta, 2.0 * kPi);
	if (t < 0) t += 2.0 * kPi;
	int i = (int)std::lround(t / (2.0 * kPi) * n);
	return i % n;
}

// Rejection sampling of the normal distribution truncated to [rmin, rmax]
double ShapeModel::sampleRadius(int i, std::mt19937& rng) const
{
	if (stddev[i] < 1e-9 || rmax[i] - rmin[i] < 1e-9) return mean[i];
	std::normal_distribution<double> normal(mean[i], stddev[i]);
	for (int tries = 0; tries < 1000; tries++)
	{
		double r = normal(rng);
		if (r >= rmin[i] && r <= rmax[i]) return r;
	}
	return mean[i];
}

std::vector<icVector2> catmullRomClosed(const std::vector<icVector2>& p, int perSegment)
{
	std::vector<icVector2> out;
	const int n = (int)p.size();
	if (n < 3) return p;
	for (int i = 0; i < n; i++)
	{
		const icVector2& p0 = p[(i - 1 + n) % n];
		const icVector2& p1 = p[i];
		const icVector2& p2 = p[(i + 1) % n];
		const icVector2& p3 = p[(i + 2) % n];
		for (int k = 0; k < perSegment; k++)
		{
			double t = (double)k / perSegment, t2 = t * t, t3 = t2 * t;
			// uniform Catmull-Rom: 0.5 * (2p1 + (-p0+p2)t + (2p0-5p1+4p2-p3)t^2 + (-p0+3p1-3p2+p3)t^3)
			double x = 0.5 * (2 * p1.x + (-p0.x + p2.x) * t + (2 * p0.x - 5 * p1.x + 4 * p2.x - p3.x) * t2
				+ (-p0.x + 3 * p1.x - 3 * p2.x + p3.x) * t3);
			double y = 0.5 * (2 * p1.y + (-p0.y + p2.y) * t + (2 * p0.y - 5 * p1.y + 4 * p2.y - p3.y) * t2
				+ (-p0.y + 3 * p1.y - 3 * p2.y + p3.y) * t3);
			out.push_back(icVector2(x, y));
		}
	}
	return out;
}

std::vector<icVector2> ShapeModel::sample(std::mt19937& rng, int controlAngles, int outPoints,
	double correlation) const
{
	std::vector<icVector2> ctrl;
	if (empty() || controlAngles < 3) return ctrl;
	std::normal_distribution<double> unit(0.0, 1.0);
	const double rho = std::min(std::max(correlation, 0.0), 1.0);
	const double shared = unit(rng);  // only used when rho > 0
	for (int k = 0; k < controlAngles; k++)
	{
		double theta = 2.0 * kPi * k / controlAngles;
		int i = angleIndex(theta);
		double r;
		if (rho <= 0.0)
			r = sampleRadius(i, rng);  // paper: independent truncated normal per angle
		else
		{
			double z = std::sqrt(rho) * shared + std::sqrt(1.0 - rho) * unit(rng);
			r = std::min(std::max(mean[i] + stddev[i] * z, rmin[i]), rmax[i]);
		}
		ctrl.push_back(icVector2(r * std::cos(theta), r * std::sin(theta)));
	}
	int perSegment = std::max(1, outPoints / controlAngles);
	return catmullRomClosed(ctrl, perSegment);
}

std::vector<icVector2> ShapeModel::curve(const std::vector<double>& r) const
{
	std::vector<icVector2> out;
	const int n = (int)r.size();
	for (int i = 0; i < n; i++)
	{
		double theta = 2.0 * kPi * i / n;
		out.push_back(icVector2(r[i] * std::cos(theta), r[i] * std::sin(theta)));
	}
	return out;
}

std::vector<icVector2> ShapeModel::meanContour() const { return curve(mean); }
std::vector<icVector2> ShapeModel::minContour() const { return curve(rmin); }
std::vector<icVector2> ShapeModel::maxContour() const { return curve(rmax); }
