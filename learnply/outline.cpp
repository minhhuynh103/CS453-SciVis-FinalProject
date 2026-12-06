#include "outline.h"
#include "drawUtil.h"

void OutlineSet::startOutline()
{
	outlines.push_back(Outline());
}

void OutlineSet::addPoint(double x, double y)
{
	if (outlines.empty()) startOutline();
	outlines.back().points.push_back(icVector2(x, y));
}

void OutlineSet::closeOutline()
{
	// TODO: drop outlines with fewer than 3 points
}

bool OutlineSet::save(const std::string& path) const
{
	// TODO
	return false;
}

bool OutlineSet::load(const std::string& path)
{
	// TODO
	return false;
}

void OutlineSet::draw() const
{
	// TODO: build a PolyLine per outline and call drawPolyLine (orange),
	//       and drawSphere for each spike mark (green)
}
