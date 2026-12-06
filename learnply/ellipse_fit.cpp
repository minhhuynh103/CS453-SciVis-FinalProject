#include "ellipse_fit.h"
#include <cmath>

Ellipse fitEllipse(const std::vector<icVector2>& pts, double lambda, int iterations)
{
	Ellipse e;
	// TODO: initialize a, c1, c2 from the data (see paper), then gradient descent on Eq. 2
	return e;
}

std::vector<icVector2> alignToEllipse(const std::vector<icVector2>& pts, const Ellipse& e)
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
