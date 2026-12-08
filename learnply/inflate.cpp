#include "inflate.h"
#include "ellipse_fit.h"
#include "shape_model.h"  // rayDistance
#include "GL/freeglut.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>

static const double kPi = 3.14159265358979323846;

// ---------------------------------------------------------------- depth image

double DepthImage::sample(double x, double y) const
{
	if (res < 2) return 0.0;
	// pixel centers are at -halfSize + (i + 0.5) * px
	double px = 2.0 * halfSize / res;
	double fx = (x + halfSize) / px - 0.5, fy = (y + halfSize) / px - 0.5;
	int i = (int)std::floor(fx), j = (int)std::floor(fy);
	double tx = fx - i, ty = fy - j;
	auto get = [&](int a, int b) -> double
	{
		if (a < 0 || b < 0 || a >= res || b >= res) return 0.0;
		return at(a, b);
	};
	return (1 - tx) * (1 - ty) * get(i, j) + tx * (1 - ty) * get(i + 1, j)
		+ (1 - tx) * ty * get(i, j + 1) + tx * ty * get(i + 1, j + 1);
}

static bool insidePolygon(const std::vector<icVector2>& poly, double x, double y)
{
	bool in = false;
	const size_t n = poly.size();
	for (size_t i = 0, j = n - 1; i < n; j = i++)
	{
		const icVector2& a = poly[i];
		const icVector2& b = poly[j];
		if (((a.y > y) != (b.y > y)) && (x < (b.x - a.x) * (y - a.y) / (b.y - a.y) + a.x))
			in = !in;
	}
	return in;
}

DepthImage rasterizeMask(const std::vector<icVector2>& outline, int res, double halfSize)
{
	DepthImage img;
	img.res = res;
	img.halfSize = halfSize;
	img.value.assign((size_t)res * res, 0.0f);
	double px = 2.0 * halfSize / res;
	for (int j = 0; j < res; j++)
		for (int i = 0; i < res; i++)
		{
			double x = -halfSize + (i + 0.5) * px, y = -halfSize + (j + 0.5) * px;
			img.at(i, j) = insidePolygon(outline, x, y) ? 1.0f : 0.0f;
		}
	return img;
}

void gaussianBlur(DepthImage& img, double radius)
{
	const int n = img.res;
	const double sigma = std::max(radius / 2.0, 0.5);
	const int h = std::max(1, (int)std::ceil(radius));
	std::vector<double> k(2 * h + 1);
	double sum = 0.0;
	for (int t = -h; t <= h; t++) { k[t + h] = std::exp(-0.5 * t * t / (sigma * sigma)); sum += k[t + h]; }
	for (double& v : k) v /= sum;

	std::vector<float> tmp(img.value.size(), 0.0f);
	// rows (pixels outside the image count as 0)
	for (int j = 0; j < n; j++)
		for (int i = 0; i < n; i++)
		{
			double acc = 0.0;
			for (int t = -h; t <= h; t++)
			{
				int ii = i + t;
				if (ii >= 0 && ii < n) acc += k[t + h] * img.at(ii, j);
			}
			tmp[(size_t)j * n + i] = (float)acc;
		}
	// columns
	for (int j = 0; j < n; j++)
		for (int i = 0; i < n; i++)
		{
			double acc = 0.0;
			for (int t = -h; t <= h; t++)
			{
				int jj = j + t;
				if (jj >= 0 && jj < n) acc += k[t + h] * tmp[(size_t)jj * n + i];
			}
			img.at(i, j) = (float)acc;
		}
}

void gaussianCascade(DepthImage& img, const DepthImage& mask)
{
	const double radii[] = { 32, 16, 8, 4, 2, 1 };
	for (double r : radii)
	{
		gaussianBlur(img, r);
		for (size_t p = 0; p < img.value.size(); p++) img.value[p] *= mask.value[p];
	}
}

// ---------------------------------------------------------------- mesh

void TriMesh::computeNormals()
{
	normals.assign(verts.size(), icVector3(0.0, 0.0, 0.0));
	for (size_t t = 0; t + 2 < tris.size(); t += 3)
	{
		const icVector3& a = verts[tris[t]];
		const icVector3& b = verts[tris[t + 1]];
		const icVector3& c = verts[tris[t + 2]];
		icVector3 n = cross(b - a, c - a);  // length = 2 * area: area weighting
		normals[tris[t]] += n;
		normals[tris[t + 1]] += n;
		normals[tris[t + 2]] += n;
	}
	for (icVector3& n : normals)
	{
		double len = length(n);
		if (len > 1e-12) n *= 1.0 / len;
	}
}

double TriMesh::area() const
{
	double s = 0.0;
	for (size_t t = 0; t + 2 < tris.size(); t += 3)
		s += 0.5 * length(cross(verts[tris[t + 1]] - verts[tris[t]], verts[tris[t + 2]] - verts[tris[t]]));
	return s;
}

double TriMesh::volume() const
{
	double s = 0.0;
	for (size_t t = 0; t + 2 < tris.size(); t += 3)
		s += dot(verts[tris[t]], cross(verts[tris[t + 1]], verts[tris[t + 2]])) / 6.0;
	return std::fabs(s);
}

bool TriMesh::savePly(const std::string& path) const
{
	FILE* f = fopen(path.c_str(), "w");
	if (!f) return false;
	fprintf(f, "ply\nformat ascii 1.0\nelement vertex %d\nproperty float x\nproperty float y\nproperty float z\n"
		"property float nx\nproperty float ny\nproperty float nz\nelement face %d\nproperty list uchar int vertex_indices\nend_header\n",
		(int)verts.size(), numTris());
	for (size_t i = 0; i < verts.size(); i++)
	{
		const icVector3& v = verts[i];
		icVector3 n = (i < normals.size()) ? normals[i] : icVector3(0, 0, 0);
		fprintf(f, "%g %g %g %g %g %g\n", v.x, v.y, v.z, n.x, n.y, n.z);
	}
	for (size_t t = 0; t + 2 < tris.size(); t += 3)
		fprintf(f, "3 %d %d %d\n", tris[t], tris[t + 1], tris[t + 2]);
	fclose(f);
	return true;
}

TriMesh icosphere(int subdivisions)
{
	TriMesh m;
	const double p = (1.0 + std::sqrt(5.0)) / 2.0;
	const double base[12][3] = { {-1, p, 0}, {1, p, 0}, {-1, -p, 0}, {1, -p, 0}, {0, -1, p}, {0, 1, p},
		{0, -1, -p}, {0, 1, -p}, {p, 0, -1}, {p, 0, 1}, {-p, 0, -1}, {-p, 0, 1} };
	for (auto& v : base)
	{
		icVector3 u(v[0], v[1], v[2]);
		normalize(u);
		m.verts.push_back(u);
	}
	m.tris = { 0,11,5, 0,5,1, 0,1,7, 0,7,10, 0,10,11, 1,5,9, 5,11,4, 11,10,2, 10,7,6, 7,1,8,
		3,9,4, 3,4,2, 3,2,6, 3,6,8, 3,8,9, 4,9,5, 2,4,11, 6,2,10, 8,6,7, 9,8,1 };

	for (int s = 0; s < subdivisions; s++)
	{
		std::map<std::pair<int, int>, int> mid;
		auto midpoint = [&](int a, int b)
		{
			std::pair<int, int> key(std::min(a, b), std::max(a, b));
			auto it = mid.find(key);
			if (it != mid.end()) return it->second;
			icVector3 u = m.verts[a] + m.verts[b];
			normalize(u);
			m.verts.push_back(u);
			int id = (int)m.verts.size() - 1;
			mid[key] = id;
			return id;
		};
		std::vector<int> next;
		for (size_t t = 0; t + 2 < m.tris.size(); t += 3)
		{
			int a = m.tris[t], b = m.tris[t + 1], c = m.tris[t + 2];
			int ab = midpoint(a, b), bc = midpoint(b, c), ca = midpoint(c, a);
			int add[] = { a, ab, ca,  b, bc, ab,  c, ca, bc,  ab, bc, ca };
			next.insert(next.end(), add, add + 12);
		}
		m.tris.swap(next);
	}
	return m;
}

// ---------------------------------------------------------------- Step 4

VirionBody inflateOutline(const std::vector<icVector2>& outline, double flatness, int resolution, int subdivisions)
{
	VirionBody body;
	body.outline = outline;
	if (outline.size() < 3) return body;

	// principal dimensions from the ellipse of the outline
	EllipseFit e = fitEllipse(outline, 0.01, 1500);
	body.d1 = 2.0 * std::max(e.a, e.b);
	body.d2 = 2.0 * std::min(e.a, e.b);
	body.FI = flatness;
	body.d3 = flatness * body.d2;
	body.EI = (body.d1 > 0) ? body.d2 / body.d1 : 0.0;

	// 1-2: mask and Gaussian cascade
	double rmax = 0.0;
	for (const icVector2& p : outline) rmax = std::max(rmax, length(p));
	double halfSize = 1.1 * rmax;
	DepthImage mask = rasterizeMask(outline, resolution, halfSize);
	body.depth = mask;
	gaussianCascade(body.depth, mask);
	// scale so the thickest point is exactly d3 (the cascade leaves the peak slightly below 1)
	float peak = 0.0f;
	for (float v : body.depth.value) peak = std::max(peak, v);
	if (peak > 0.0f)
		for (float& v : body.depth.value) v /= peak;

	// 3-4: sphere -> projected onto z = 0 and stretched onto the outline -> inflated
	TriMesh m = icosphere(subdivisions);
	for (icVector3& v : m.verts)
	{
		double rho = std::sqrt(v.x * v.x + v.y * v.y);  // 0 at the poles, 1 on the equator
		double phi = std::atan2(v.y, v.x);
		double rc = rayDistance(outline, phi);       // outline radius in this direction
		if (rc < 0.0) rc = rmax;
		double x = rho * rc * std::cos(phi), y = rho * rc * std::sin(phi);
		double z = 0.5 * body.d3 * body.depth.sample(x, y);
		if (rho > 0.999) z = 0.0;  // exactly on the outline
		v = icVector3(x, y, (v.z >= 0.0) ? z : -z);
	}
	m.computeNormals();
	body.mesh = m;
	return body;
}

// ---------------------------------------------------------------- drawing

// rainbow (blue -> red), as in Project 1
static void rainbow(double t, float& r, float& g, float& b)
{
	t = std::min(std::max(t, 0.0), 1.0);
	double h = (1.0 - t) * 240.0 / 60.0;  // hue 240 (blue) .. 0 (red)
	int i = (int)std::floor(h);
	double f = h - i, q = 1 - f;
	switch (i)
	{
	case 0: r = 1; g = (float)f; b = 0; break;
	case 1: r = (float)q; g = 1; b = 0; break;
	case 2: r = 0; g = 1; b = (float)f; break;
	case 3: r = 0; g = (float)q; b = 1; break;
	default: r = 0; g = 0; b = 1; break;
	}
}

void drawVirionBody(const VirionBody& body, double cx, double cy, double s, bool colorByHeight, bool wireframe)
{
	const TriMesh& m = body.mesh;
	if (m.tris.empty()) return;
	const double half = std::max(0.5 * body.d3, 1e-9);

	glPushAttrib(GL_ENABLE_BIT | GL_LIGHTING_BIT | GL_CURRENT_BIT | GL_LINE_BIT | GL_POLYGON_BIT | GL_DEPTH_BUFFER_BIT);
	glEnable(GL_DEPTH_TEST);
	glShadeModel(GL_SMOOTH);
	glEnable(GL_LIGHTING);
	glEnable(GL_LIGHT0);
	glEnable(GL_LIGHT1);
	glLightModeli(GL_LIGHT_MODEL_TWO_SIDE, GL_TRUE);
	glEnable(GL_COLOR_MATERIAL);
	glColorMaterial(GL_FRONT_AND_BACK, GL_AMBIENT_AND_DIFFUSE);
	GLfloat spec[] = { 0.25f, 0.25f, 0.25f, 1.0f };
	glMaterialfv(GL_FRONT_AND_BACK, GL_SPECULAR, spec);
	glMaterialf(GL_FRONT_AND_BACK, GL_SHININESS, 30.0f);
	glEnable(GL_POLYGON_OFFSET_FILL);
	glPolygonOffset(1.0f, 1.0f);

	glBegin(GL_TRIANGLES);
	for (size_t t = 0; t < m.tris.size(); t++)
	{
		int i = m.tris[t];
		const icVector3& v = m.verts[i];
		const icVector3& n = m.normals[i];
		float r = 0.85f, g = 0.62f, b = 0.45f;  // membrane color
		if (colorByHeight) rainbow(std::fabs(v.z) / half, r, g, b);
		glColor3f(r, g, b);
		glNormal3d(n.x, n.y, n.z);
		glVertex3d(cx + v.x * s, cy + v.y * s, v.z * s);
	}
	glEnd();

	if (wireframe)
	{
		glDisable(GL_LIGHTING);
		glColor3f(0.15f, 0.15f, 0.15f);
		glLineWidth(1.0f);
		for (size_t t = 0; t + 2 < m.tris.size(); t += 3)
		{
			glBegin(GL_LINE_LOOP);
			for (int k = 0; k < 3; k++)
			{
				const icVector3& v = m.verts[m.tris[t + k]];
				glVertex3d(cx + v.x * s, cy + v.y * s, v.z * s);
			}
			glEnd();
		}
	}

	// the outline at z = 0
	glDisable(GL_LIGHTING);
	glLineWidth(2.0f);
	glColor3f(1.0f, 0.45f, 0.0f);
	glBegin(GL_LINE_LOOP);
	for (const icVector2& p : body.outline) glVertex3d(cx + p.x * s, cy + p.y * s, 0.0);
	glEnd();
	glPopAttrib();
}

void drawDepthImage(const VirionBody& body, double cx, double cy, double s)
{
	const DepthImage& d = body.depth;
	if (d.res == 0) return;
	const double px = 2.0 * d.halfSize / d.res;

	glPushAttrib(GL_ENABLE_BIT | GL_CURRENT_BIT | GL_LINE_BIT);
	glDisable(GL_LIGHTING);
	glDisable(GL_DEPTH_TEST);
	glBegin(GL_QUADS);
	for (int j = 0; j < d.res; j++)
		for (int i = 0; i < d.res; i++)
		{
			float v = d.at(i, j);
			glColor3f(v, v, v);
			double x0 = cx + (-d.halfSize + i * px) * s, y0 = cy + (-d.halfSize + j * px) * s;
			glVertex3d(x0, y0, 0); glVertex3d(x0 + px * s, y0, 0);
			glVertex3d(x0 + px * s, y0 + px * s, 0); glVertex3d(x0, y0 + px * s, 0);
		}
	glEnd();
	glLineWidth(2.0f);
	glColor3f(1.0f, 0.45f, 0.0f);
	glBegin(GL_LINE_LOOP);
	for (const icVector2& p : body.outline) glVertex3d(cx + p.x * s, cy + p.y * s, 0.0);
	glEnd();
	glPopAttrib();
}
