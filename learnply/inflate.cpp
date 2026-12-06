#include "inflate.h"
#include "polyhedron.h"

DepthImage rasterizeMask(const std::vector<icVector2>& outline, int resolution)
{
	DepthImage img;
	// TODO: point-in-polygon test per pixel -> 1 inside, 0 outside
	return img;
}

void gaussianCascade(DepthImage& img, const DepthImage& mask)
{
	// TODO: for r in {32,16,8,4,2,1}: blur, then multiply by mask
}

Polyhedron* inflateToMesh(const std::vector<icVector2>& outline, const DepthImage& depth, double d3)
{
	// TODO: sphere mesh -> project to z = 0 -> look up depth -> set z
	return nullptr;
}
