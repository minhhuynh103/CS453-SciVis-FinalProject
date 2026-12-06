#pragma once
// Step 4 (Minh): inflate a 2D outline into a 3D virion mesh (height field).
// Paper: Section 4.2 (binary mask, Gaussian cascade r = 32,16,8,4,2,1,
// project a sphere mesh onto the outline, z = +/- (d3/2) * depth).
#include "icVector.h"
#include <vector>

class Polyhedron;

struct DepthImage
{
	int width = 0, height = 0;
	std::vector<float> value;  // row-major, 0 outside, up to 1 inside
};

DepthImage rasterizeMask(const std::vector<icVector2>& outline, int resolution = 256);  // TODO
void gaussianCascade(DepthImage& img, const DepthImage& mask);                           // TODO
Polyhedron* inflateToMesh(const std::vector<icVector2>& outline, const DepthImage& depth, double d3);  // TODO
