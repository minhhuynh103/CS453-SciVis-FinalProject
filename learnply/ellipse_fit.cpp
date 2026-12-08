#include "ellipse_fit.h"
#include <cmath>

static const double kPi = 3.14159265358979323846;

namespace
{
	struct Params
	{
		double c1x, c1y, c2x, c2y, a;
	};

	// Eq. 2 and its gradient, on points already centered and scaled
	double objective(const std::vector<icVector2>& p, const Params& q, double lambda, Params* grad)
	{
		const double n = (double)p.size();
		double f = 0.0;
		Params g = { 0, 0, 0, 0, 0 };
		for (const icVector2& pi : p)
		{
			double dx1 = pi.x - q.c1x, dy1 = pi.y - q.c1y;
			double dx2 = pi.x - q.c2x, dy2 = pi.y - q.c2y;
			double d1 = std::sqrt(dx1 * dx1 + dy1 * dy1) + 1e-12;
			double d2 = std::sqrt(dx2 * dx2 + dy2 * dy2) + 1e-12;
			double r = d1 + d2 - 2.0 * q.a;
			f += r * r;
			// d(r^2)/dc1 = 2r * (c1 - p)/d1, same for c2; d(r^2)/da = -4r
			g.c1x += 2.0 * r * (-dx1) / d1;
			g.c1y += 2.0 * r * (-dy1) / d1;
			g.c2x += 2.0 * r * (-dx2) / d2;
			g.c2y += 2.0 * r * (-dy2) / d2;
			g.a += -4.0 * r;
		}
		f /= n;
		double reg = q.c1x * q.c1x + q.c1y * q.c1y + q.c2x * q.c2x + q.c2y * q.c2y + 4.0 * q.a * q.a;
		f += lambda / n * reg;
		if (grad)
		{
			grad->c1x = g.c1x / n + lambda / n * 2.0 * q.c1x;
			grad->c1y = g.c1y / n + lambda / n * 2.0 * q.c1y;
			grad->c2x = g.c2x / n + lambda / n * 2.0 * q.c2x;
			grad->c2y = g.c2y / n + lambda / n * 2.0 * q.c2y;
			grad->a = g.a / n + lambda / n * 8.0 * q.a;
		}
		return f;
	}

	// Plain gradient descent with a step that grows while the objective drops
	// and shrinks when a step overshoots
	Params descend(const std::vector<icVector2>& p, Params q, double lambda, int iterations, double* fOut)
	{
		double step = 0.05;
		Params g;
		double f = objective(p, q, lambda, &g);
		for (int it = 0; it < iterations; it++)
		{
			Params t = { q.c1x - step * g.c1x, q.c1y - step * g.c1y,
				q.c2x - step * g.c2x, q.c2y - step * g.c2y, q.a - step * g.a };
			Params gt;
			double ft = objective(p, t, lambda, &gt);
			if (ft < f)
			{
				q = t; g = gt; f = ft;
				step *= 1.1;
			}
			else
			{
				step *= 0.5;
				if (step < 1e-12) break;
			}
		}
		*fOut = f;
		return q;
	}
}

EllipseFit fitEllipse(const std::vector<icVector2>& pts, double lambda, int iterations)
{
	EllipseFit e;
	if (pts.size() < 3) return e;

	// Center on the mean point p_mu and scale so the farthest point is at distance 1.
	// The paper's initialization (foci at (+-amax/2, 0)) assumes this centering.
	icVector2 mean(0.0, 0.0);
	for (const icVector2& p : pts) mean += p;
	mean *= 1.0 / (double)pts.size();
	double amax = 0.0, meanDist = 0.0;
	for (const icVector2& p : pts)
	{
		double d = length(p - mean);
		meanDist += d;
		if (d > amax) amax = d;
	}
	meanDist /= (double)pts.size();
	if (amax < 1e-12) return e;

	std::vector<icVector2> q;
	for (const icVector2& p : pts) q.push_back((p - mean) * (1.0 / amax));

	// Paper's initialization: a = mean distance to p_mu, foci at (+-amax/2, 0).
	// Gradient descent can get stuck turning the foci by 90 degrees, so we also
	// start from the same foci rotated by 45, 90 and 135 degrees and keep the best.
	Params best = { 0, 0, 0, 0, 0 };
	double bestF = 1e300;
	for (int k = 0; k < 4; k++)
	{
		double ang = k * kPi / 4.0;
		double cx = 0.5 * std::cos(ang), cy = 0.5 * std::sin(ang);
		Params start = { -cx, -cy, cx, cy, meanDist / amax };
		double f;
		Params r = descend(q, start, lambda, iterations, &f);
		if (f < bestF) { bestF = f; best = r; }
	}

	// Back to input units
	e.c1 = icVector2(best.c1x * amax + mean.x, best.c1y * amax + mean.y);
	e.c2 = icVector2(best.c2x * amax + mean.x, best.c2y * amax + mean.y);
	e.a = std::fabs(best.a) * amax;
	e.center = (e.c1 + e.c2) * 0.5;
	icVector2 axis = e.c2 - e.c1;
	double halfFocal = 0.5 * length(axis);
	if (halfFocal > e.a) halfFocal = e.a;  // should not happen for a good fit
	e.b = std::sqrt(e.a * e.a - halfFocal * halfFocal);
	e.theta = (length(axis) > 1e-12) ? std::atan2(axis.y, axis.x) : 0.0;
	// keep theta in (-pi/2, pi/2]: the major axis has no direction
	if (e.theta <= -kPi / 2) e.theta += kPi;
	if (e.theta > kPi / 2) e.theta -= kPi;

	double sq = 0.0;
	for (const icVector2& p : pts)
	{
		double r = 0.5 * (length(p - e.c1) + length(p - e.c2)) - e.a;
		sq += r * r;
	}
	e.rmsError = std::sqrt(sq / (double)pts.size());
	return e;
}

std::vector<icVector2> alignToEllipse(const std::vector<icVector2>& pts, const EllipseFit& e)
{
	std::vector<icVector2> out;
	double c = std::cos(-e.theta), s = std::sin(-e.theta);
	for (const icVector2& p : pts)
	{
		double x = p.x - e.center.x, y = p.y - e.center.y;
		out.push_back(icVector2(c * x - s * y, s * x + c * y));
	}
	return out;
}

std::vector<icVector2> resampleClosed(const std::vector<icVector2>& pts, int n)
{
	std::vector<icVector2> out;
	const size_t m = pts.size();
	if (m < 2 || n < 1) return pts;

	std::vector<double> cum(m + 1, 0.0);  // arc length at each vertex, back to the start
	for (size_t i = 0; i < m; i++)
		cum[i + 1] = cum[i] + length(pts[(i + 1) % m] - pts[i]);
	double total = cum[m];
	if (total < 1e-12) return pts;

	size_t seg = 0;
	for (int k = 0; k < n; k++)
	{
		double s = total * k / n;
		while (seg + 1 < m && cum[seg + 1] < s) seg++;
		double len = cum[seg + 1] - cum[seg];
		double t = (len > 1e-12) ? (s - cum[seg]) / len : 0.0;
		const icVector2& p = pts[seg];
		const icVector2& q = pts[(seg + 1) % m];
		out.push_back(p + (q - p) * t);
	}
	return out;
}

std::vector<icVector2> ellipsePoints(const EllipseFit& e, int n)
{
	std::vector<icVector2> out;
	double c = std::cos(e.theta), s = std::sin(e.theta);
	for (int k = 0; k < n; k++)
	{
		double t = 2.0 * kPi * k / n;
		double x = e.a * std::cos(t), y = e.b * std::sin(t);
		out.push_back(icVector2(e.center.x + c * x - s * y, e.center.y + s * x + c * y));
	}
	return out;
}
