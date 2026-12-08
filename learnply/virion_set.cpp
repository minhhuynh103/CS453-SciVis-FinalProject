#include "virion_set.h"
#include "outline.h"
#include "GL/freeglut.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <iostream>

static const double kPi = 3.14159265358979323846;

// One color per virion
static const float kColors[][3] = {
	{0.90f, 0.45f, 0.05f}, {0.12f, 0.47f, 0.71f}, {0.17f, 0.63f, 0.17f}, {0.84f, 0.15f, 0.16f},
	{0.58f, 0.40f, 0.74f}, {0.55f, 0.34f, 0.29f}, {0.89f, 0.47f, 0.76f}, {0.50f, 0.50f, 0.50f},
	{0.74f, 0.74f, 0.13f}, {0.09f, 0.75f, 0.81f}
};
static const int kNumColors = 10;

static std::string baseName(const std::string& path)
{
	size_t slash = path.find_last_of("/\\");
	std::string name = (slash == std::string::npos) ? path : path.substr(slash + 1);
	const std::string suffix = "_outlines.txt";
	if (name.size() > suffix.size() && name.compare(name.size() - suffix.size(), suffix.size(), suffix) == 0)
		name = name.substr(0, name.size() - suffix.size());
	return name;
}

int VirionSet::load(const std::vector<std::string>& outlineFiles, int samples)
{
	virions.clear();
	for (const std::string& file : outlineFiles)
	{
		OutlineSet set;
		if (!set.load(file)) continue;
		if (set.nmPerPixel <= 0.0)
		{
			std::cout << "  skipped " << file << ": no nm per pixel" << std::endl;
			continue;
		}
		int k = 0;
		for (const Outline& o : set.outlines)
		{
			if (!o.closed || o.points.size() < 3) continue;
			TracedVirion v;
			v.name = baseName(file) + (k > 0 ? "#" + std::to_string(k + 1) : "");
			v.nmPerPixel = set.nmPerPixel;
			v.tracedPoints = (int)o.points.size();
			// pixels (y down) -> nm (y up)
			std::vector<icVector2> nm;
			for (const icVector2& p : o.points)
				nm.push_back(icVector2(p.x * set.nmPerPixel, -p.y * set.nmPerPixel));
			v.outline = resampleClosed(nm, samples);
			for (const SpikeMark& s : o.spikes)
				v.spikes.push_back(icVector2(s.pos.x * set.nmPerPixel, -s.pos.y * set.nmPerPixel));
			virions.push_back(v);
			k++;
		}
	}
	return (int)virions.size();
}

void VirionSet::fitAndAlign()
{
	for (TracedVirion& v : virions)
	{
		v.ellipse = fitEllipse(v.outline);
		v.alignedOutline = alignToEllipse(v.outline, v.ellipse);
		v.alignedSpikes = alignToEllipse(v.spikes, v.ellipse);
	}
}

void VirionSet::printTable(FILE* out) const
{
	fprintf(out, "\nStep 2: ellipse fit (nm)\n");
	fprintf(out, "%-18s %7s %7s %7s %7s %6s %7s %6s %6s\n",
		"virion", "2a", "2b", "a", "b", "b/a", "theta", "rms", "spikes");
	double sumD = 0, sumD2 = 0, sumEI = 0;
	for (const TracedVirion& v : virions)
	{
		const EllipseFit& e = v.ellipse;
		double ei = (e.a > 0) ? e.b / e.a : 0.0;
		fprintf(out, "%-18s %7.1f %7.1f %7.1f %7.1f %6.3f %7.1f %6.2f %6d\n",
			v.name.c_str(), 2 * e.a, 2 * e.b, e.a, e.b, ei, e.theta * 180.0 / kPi, e.rmsError, (int)v.spikes.size());
		double d = e.a + e.b;  // mean diameter
		sumD += d; sumD2 += d * d; sumEI += ei;
	}
	int n = (int)virions.size();
	if (n > 0)
	{
		double mean = sumD / n;
		double sd = (n > 1) ? std::sqrt(std::max(0.0, (sumD2 - n * mean * mean) / (n - 1))) : 0.0;
		fprintf(out, "mean diameter (a + b): %.1f nm, sd %.1f nm; mean b/a (elongation index): %.3f; n = %d\n",
			mean, sd, sumEI / n, n);
	}
	fprintf(out, "theta = major-axis angle in the image (degrees, y up); rms = fit error\n\n");
}

double VirionSet::maxRadius() const
{
	double r = 0.0;
	for (const TracedVirion& v : virions)
	{
		for (const icVector2& p : v.alignedOutline) r = std::max(r, length(p));
		for (const icVector2& p : v.alignedSpikes) r = std::max(r, length(p));
	}
	return r;
}

static void lineLoop(const std::vector<icVector2>& pts, double ox, double oy, double s)
{
	glBegin(GL_LINE_LOOP);
	for (const icVector2& p : pts) glVertex3d(ox + p.x * s, oy + p.y * s, 0.0);
	glEnd();
}

static void dots(const std::vector<icVector2>& pts, double ox, double oy, double s)
{
	glBegin(GL_POINTS);
	for (const icVector2& p : pts) glVertex3d(ox + p.x * s, oy + p.y * s, 0.0);
	glEnd();
}

void VirionSet::drawFits(double cx, double cy, double cellSize, double worldPerNm) const
{
	const int n = (int)virions.size();
	if (n == 0) return;
	const int cols = (n <= 4) ? n : (n + 1) / 2;
	const int rows = (n + cols - 1) / cols;

	glPushAttrib(GL_ENABLE_BIT | GL_CURRENT_BIT | GL_LINE_BIT | GL_POINT_BIT);
	glDisable(GL_LIGHTING);
	glDisable(GL_DEPTH_TEST);
	for (int i = 0; i < n; i++)
	{
		const TracedVirion& v = virions[i];
		int r = i / cols, c = i % cols;
		// cell center; each virion is drawn around its own ellipse center
		double ox = cx + (c - (cols - 1) * 0.5) * cellSize;
		double oy = cy - (r - (rows - 1) * 0.5) * cellSize;
		std::vector<icVector2> outline, spikes, ell;
		for (const icVector2& p : v.outline) outline.push_back(p - v.ellipse.center);
		for (const icVector2& p : v.spikes) spikes.push_back(p - v.ellipse.center);
		for (const icVector2& p : ellipsePoints(v.ellipse, 120)) ell.push_back(p - v.ellipse.center);

		glLineWidth(1.5f);
		glColor3f(0.2f, 0.4f, 0.9f);  // fitted ellipse: blue
		lineLoop(ell, ox, oy, worldPerNm);
		// major axis
		double ca = std::cos(v.ellipse.theta), sa = std::sin(v.ellipse.theta);
		glBegin(GL_LINES);
		glVertex3d(ox - ca * v.ellipse.a * worldPerNm, oy - sa * v.ellipse.a * worldPerNm, 0.0);
		glVertex3d(ox + ca * v.ellipse.a * worldPerNm, oy + sa * v.ellipse.a * worldPerNm, 0.0);
		glEnd();

		glLineWidth(2.5f);
		glColor3f(1.0f, 0.55f, 0.0f);  // traced outline: orange
		lineLoop(outline, ox, oy, worldPerNm);

		glPointSize(6.0f);
		glColor3f(0.1f, 0.75f, 0.1f);  // spikes: green
		dots(spikes, ox, oy, worldPerNm);
		glColor3f(0.2f, 0.4f, 0.9f);   // foci
		dots({ v.ellipse.c1 - v.ellipse.center, v.ellipse.c2 - v.ellipse.center }, ox, oy, worldPerNm);
	}
	glPopAttrib();
}

void VirionSet::drawAligned(double cx, double cy, double worldPerNm) const
{
	glPushAttrib(GL_ENABLE_BIT | GL_CURRENT_BIT | GL_LINE_BIT | GL_POINT_BIT);
	glDisable(GL_LIGHTING);
	glDisable(GL_DEPTH_TEST);

	// axes through the common center
	double r = maxRadius() * worldPerNm * 1.05;
	glLineWidth(1.0f);
	glColor3f(0.6f, 0.6f, 0.6f);
	glBegin(GL_LINES);
	glVertex3d(cx - r, cy, 0); glVertex3d(cx + r, cy, 0);
	glVertex3d(cx, cy - r, 0); glVertex3d(cx, cy + r, 0);
	glEnd();

	for (size_t i = 0; i < virions.size(); i++)
	{
		const float* col = kColors[i % kNumColors];
		glColor3f(col[0], col[1], col[2]);
		glLineWidth(2.5f);
		lineLoop(virions[i].alignedOutline, cx, cy, worldPerNm);
		glPointSize(6.0f);
		dots(virions[i].alignedSpikes, cx, cy, worldPerNm);
	}
	glPopAttrib();
}

// ---------------------------------------------------------------- Step 3

void drawShapeModel(const ShapeModel& model, const std::vector<std::vector<icVector2>>& generated,
	double cx, double cy, double s)
{
	glPushAttrib(GL_ENABLE_BIT | GL_CURRENT_BIT | GL_LINE_BIT);
	glDisable(GL_LIGHTING);
	glDisable(GL_DEPTH_TEST);

	glLineWidth(1.0f);
	glColor3f(0.82f, 0.82f, 0.82f);  // inputs and their augmented copies
	for (const std::vector<icVector2>& c : model.augmented()) lineLoop(c, cx, cy, s);

	glEnable(GL_LINE_STIPPLE);
	glLineStipple(2, 0x00FF);
	glLineWidth(1.5f);
	glColor3f(0.45f, 0.45f, 0.45f);  // smallest / largest radius seen at each angle
	lineLoop(model.minContour(), cx, cy, s);
	lineLoop(model.maxContour(), cx, cy, s);
	glDisable(GL_LINE_STIPPLE);

	glLineWidth(2.5f);
	for (size_t i = 0; i < generated.size(); i++)
	{
		const float* col = kColors[i % kNumColors];
		glColor3f(col[0], col[1], col[2]);
		lineLoop(generated[i], cx, cy, s);
	}

	glLineWidth(3.0f);
	glColor3f(0.0f, 0.0f, 0.0f);  // per-angle mean
	lineLoop(model.meanContour(), cx, cy, s);
	glPopAttrib();
}

void drawContourGrid(const std::vector<std::vector<icVector2>>& contours,
	double cx, double cy, double cellSize, double s)
{
	const int n = (int)contours.size();
	if (n == 0) return;
	const int cols = (n <= 4) ? n : (n + 1) / 2;
	const int rows = (n + cols - 1) / cols;

	glPushAttrib(GL_ENABLE_BIT | GL_CURRENT_BIT | GL_LINE_BIT);
	glDisable(GL_LIGHTING);
	glDisable(GL_DEPTH_TEST);
	glLineWidth(2.5f);
	for (int i = 0; i < n; i++)
	{
		int r = i / cols, c = i % cols;
		double ox = cx + (c - (cols - 1) * 0.5) * cellSize;
		double oy = cy - (r - (rows - 1) * 0.5) * cellSize;
		const float* col = kColors[i % kNumColors];
		glColor3f(col[0], col[1], col[2]);
		lineLoop(contours[i], ox, oy, s);
		// small cross at the origin
		double t = 0.04 * cellSize;
		glLineWidth(1.0f);
		glColor3f(0.6f, 0.6f, 0.6f);
		glBegin(GL_LINES);
		glVertex3d(ox - t, oy, 0); glVertex3d(ox + t, oy, 0);
		glVertex3d(ox, oy - t, 0); glVertex3d(ox, oy + t, 0);
		glEnd();
		glLineWidth(2.5f);
	}
	glPopAttrib();
}
