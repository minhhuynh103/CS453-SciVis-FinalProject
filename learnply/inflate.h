#pragma once
// Step 4 (Minh): inflate a 2D outline into a 3D virion body (a height field).
// Paper: Nguyen et al. 2021, Section 4.2 and Fig. 4 (c, d).
//
// 1. Binary mask of the outline: 1 inside, 0 outside.
// 2. Gaussian cascade with radius 32, 16, 8, 4, 2, 1 pixels; after each pass
//    the image is multiplied by the mask again. The result is a depth image
//    that is ~1 in the middle and falls to 0 at the outline.
// 3. A sphere mesh with nearly equal triangles is projected onto z = 0 and
//    stretched radially onto the outline.
// 4. Each vertex gets z = +-(d3 / 2) * depth(x, y): the upper half of the
//    sphere goes up, the lower half down.
// d1 >= d2 come from the ellipse fitted to the outline; d3 = FI * d2, where the
// flatness index FI is chosen by the user (keys + and -).
#include "icVector.h"
#include <string>
#include <vector>

struct DepthImage
{
	int res = 0;            // res x res pixels
	double halfSize = 0.0;  // the image covers [-halfSize, halfSize]^2 (nm)
	std::vector<float> value;  // row-major, row 0 at y = -halfSize

	float at(int i, int j) const { return value[(size_t)j * res + i]; }
	float& at(int i, int j) { return value[(size_t)j * res + i]; }
	double sample(double x, double y) const;  // bilinear, 0 outside the image
};

// Triangle mesh with per-vertex normals (the handoff to spike placement)
struct TriMesh
{
	std::vector<icVector3> verts;
	std::vector<icVector3> normals;  // unit, pointing outward
	std::vector<int> tris;           // 3 vertex indices per triangle, counter-clockwise from outside

	int numTris() const { return (int)tris.size() / 3; }
	void computeNormals();           // area-weighted vertex normals
	double area() const;             // nm^2
	double volume() const;           // nm^3 (divergence theorem)
	bool savePly(const std::string& path) const;
};

// The 3D body built from one outline
struct VirionBody
{
	std::vector<icVector2> outline;  // nm, centered, major axis on x
	DepthImage depth;
	TriMesh mesh;
	double d1 = 0, d2 = 0, d3 = 0;   // principal dimensions (nm), d1 >= d2
	double EI = 0, FI = 0;           // elongation d2/d1, flatness d3/d2
};

DepthImage rasterizeMask(const std::vector<icVector2>& outline, int res, double halfSize);
void gaussianBlur(DepthImage& img, double radius);  // separable, sigma = radius / 2
void gaussianCascade(DepthImage& img, const DepthImage& mask);
TriMesh icosphere(int subdivisions);  // unit sphere, 20 * 4^s triangles

// The whole Step 4. resolution = depth image size, subdivisions = sphere detail.
VirionBody inflateOutline(const std::vector<icVector2>& outline, double flatness = 1.0,
	int resolution = 256, int subdivisions = 4);

// Drawing: lit surface centered at (cx, cy, 0), scaled by worldPerNm.
// colorByHeight = rainbow color map on |z| / (d3 / 2); wireframe = triangle edges on top.
void drawVirionBody(const VirionBody& body, double cx, double cy, double worldPerNm,
	bool colorByHeight, bool wireframe);
// The depth image as a gray-scale picture (Fig. 4c), side by side with the outline
void drawDepthImage(const VirionBody& body, double cx, double cy, double worldPerNm);
