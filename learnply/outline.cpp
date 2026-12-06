#include "outline.h"
#include "drawUtil.h"
#include "GL/freeglut.h"
#include <cmath>
#include <fstream>
#include <iostream>
#include <sstream>

// ---------------------------------------------------------------- Outline

icVector2 Outline::centroid() const
{
	icVector2 c(0.0, 0.0);
	if (points.empty()) return c;
	for (const icVector2& p : points) c += p;
	c *= 1.0 / (double)points.size();
	return c;
}

double Outline::area() const
{
	double a = 0.0;
	const size_t n = points.size();
	for (size_t i = 0; i < n; i++)
	{
		const icVector2& p = points[i];
		const icVector2& q = points[(i + 1) % n];
		a += p.x * q.y - q.x * p.y;
	}
	return std::fabs(0.5 * a);
}

static icVector2 spikeAxis(const Outline& o, const icVector2& pos)
{
	icVector2 d = pos - o.centroid();
	double len = length(d);
	if (len < 1e-9) return icVector2(0.0, 0.0);
	return d * (1.0 / len);
}

// ---------------------------------------------------------------- editing

Outline* OutlineSet::current()
{
	return outlines.empty() ? nullptr : &outlines.back();
}

int OutlineSet::closedCount() const
{
	int n = 0;
	for (const Outline& o : outlines)
		if (o.closed) n++;
	return n;
}

void OutlineSet::addPoint(double x, double y)
{
	if (outlines.empty() || outlines.back().closed)
		outlines.push_back(Outline());
	outlines.back().points.push_back(icVector2(x, y));
}

void OutlineSet::addSpike(double x, double y)
{
	Outline* o = current();
	if (!o)
	{
		std::cout << "Trace an outline before marking spikes." << std::endl;
		return;
	}
	SpikeMark s;
	s.pos = icVector2(x, y);
	s.axis = spikeAxis(*o, s.pos);
	o->spikes.push_back(s);
}

void OutlineSet::closeOutline()
{
	Outline* o = current();
	if (!o || o->closed) return;
	if (o->points.size() < 3)
	{
		std::cout << "An outline needs at least 3 points; discarded it." << std::endl;
		outlines.pop_back();
		return;
	}
	o->closed = true;
	for (SpikeMark& s : o->spikes)  // the centroid is final now
		s.axis = spikeAxis(*o, s.pos);
	std::cout << "Closed outline " << outlines.size() << ": " << o->points.size()
		<< " points, area " << o->area() << " px^2";
	if (nmPerPixel > 0)
		std::cout << " (" << o->area() * nmPerPixel * nmPerPixel << " nm^2)";
	std::cout << std::endl;
}

void OutlineSet::undo(bool spike)
{
	Outline* o = current();
	if (!o) return;
	if (spike)
	{
		if (!o->spikes.empty()) o->spikes.pop_back();
		return;
	}
	if (o->closed)
	{
		o->closed = false;  // reopen first, so the next undo removes points
		return;
	}
	if (!o->points.empty()) o->points.pop_back();
	if (o->points.empty() && o->spikes.empty()) outlines.pop_back();
}

void OutlineSet::clear()
{
	outlines.clear();
}

// ---------------------------------------------------------------- file I/O
//
// # comment
// image data/cryoem/paper_fig3.png
// nm_per_pixel 0.357
// outline
// points 3
// 10.5 20.0
// ...
// spikes 1
// 15.0 8.0
// end

bool OutlineSet::save(const std::string& path) const
{
	std::ofstream out(path);
	if (!out)
	{
		std::cerr << "Could not write " << path << std::endl;
		return false;
	}
	out << "# CS 553 traced virion outlines (image pixels: x right, y down)\n";
	out << "image " << imagePath << "\n";
	out << "nm_per_pixel " << nmPerPixel << "\n";
	int saved = 0;
	for (const Outline& o : outlines)
	{
		if (!o.closed) continue;  // unfinished outlines are not saved
		out << "outline\n";
		out << "points " << o.points.size() << "\n";
		for (const icVector2& p : o.points) out << p.x << " " << p.y << "\n";
		out << "spikes " << o.spikes.size() << "\n";
		for (const SpikeMark& s : o.spikes) out << s.pos.x << " " << s.pos.y << "\n";
		out << "end\n";
		saved++;
	}
	std::cout << "Saved " << saved << " outline(s) to " << path << std::endl;
	return true;
}

bool OutlineSet::load(const std::string& path)
{
	std::ifstream in(path);
	if (!in)
	{
		std::cerr << "Could not read " << path << std::endl;
		return false;
	}
	std::vector<Outline> loaded;
	std::string line;
	while (std::getline(in, line))
	{
		if (line.empty() || line[0] == '#') continue;
		std::istringstream ls(line);
		std::string key;
		ls >> key;
		if (key == "image")
		{
			std::getline(ls >> std::ws, imagePath);
		}
		else if (key == "nm_per_pixel")
		{
			ls >> nmPerPixel;
		}
		else if (key == "outline")
		{
			Outline o;
			std::string word;
			size_t n = 0;
			in >> word >> n;  // "points N"
			for (size_t i = 0; i < n; i++)
			{
				double x, y;
				in >> x >> y;
				o.points.push_back(icVector2(x, y));
			}
			in >> word >> n;  // "spikes M"
			for (size_t i = 0; i < n; i++)
			{
				double x, y;
				in >> x >> y;
				SpikeMark s;
				s.pos = icVector2(x, y);
				o.spikes.push_back(s);
			}
			in >> word;       // "end"
			if (!in || word != "end")
			{
				std::cerr << "Bad outline block in " << path << std::endl;
				return false;
			}
			o.closed = true;
			for (SpikeMark& s : o.spikes) s.axis = spikeAxis(o, s.pos);
			loaded.push_back(o);
			std::getline(in, line);  // rest of the "end" line
		}
	}
	outlines = loaded;
	std::cout << "Loaded " << outlines.size() << " outline(s) from " << path << std::endl;
	return true;
}

// ---------------------------------------------------------------- drawing

void OutlineSet::draw(const std::function<icVector2(const icVector2&)>& toWorld, double markSize) const
{
	glPushAttrib(GL_ENABLE_BIT | GL_CURRENT_BIT | GL_LINE_BIT | GL_POINT_BIT | GL_DEPTH_BUFFER_BIT);
	glDisable(GL_LIGHTING);
	glDisable(GL_DEPTH_TEST);  // always on top of the image

	for (const Outline& o : outlines)
	{
		const size_t n = o.points.size();
		if (n == 0) continue;

		// contour: orange when closed, yellow while still being traced
		float R = 1.0f, G = o.closed ? 0.55f : 0.85f, B = 0.0f;
		PolyLine pl;
		size_t segs = o.closed ? n : n - 1;
		for (size_t i = 0; i < segs; i++)
		{
			icVector2 a = toWorld(o.points[i]);
			icVector2 b = toWorld(o.points[(i + 1) % n]);
			pl.push_back(LineSegment(a.x, a.y, 0.0, b.x, b.y, 0.0));
		}
		if (!pl.empty()) drawPolyLine(pl, 3.5, R, G, B);

		// clicked points
		glPointSize(o.closed ? 6.0f : 9.0f);
		glColor3f(0.75f, 0.0f, 0.0f);
		glBegin(GL_POINTS);
		for (const icVector2& p : o.points)
		{
			icVector2 w = toWorld(p);
			glVertex3d(w.x, w.y, 0.0);
		}
		glEnd();

		// spikes: green circle with a short tick pointing outward
		glLineWidth(3.0f);
		glColor3f(0.1f, 0.85f, 0.1f);
		for (const SpikeMark& s : o.spikes)
		{
			icVector2 c = toWorld(s.pos);
			glBegin(GL_LINE_LOOP);
			for (int k = 0; k < 24; k++)
			{
				double t = 2.0 * 3.14159265358979 * k / 24;
				glVertex3d(c.x + markSize * std::cos(t), c.y + markSize * std::sin(t), 0.0);
			}
			glEnd();
			// axis is in image space (y down): flip y for the scene
			icVector2 tip = toWorld(s.pos + s.axis * 1.0) - toWorld(s.pos);
			double tl = length(tip);
			if (tl > 1e-12)
			{
				tip = tip * (markSize * 1.6 / tl);
				glBegin(GL_LINES);
				glVertex3d(c.x, c.y, 0.0);
				glVertex3d(c.x + tip.x, c.y + tip.y, 0.0);
				glEnd();
			}
		}
	}

	glPopAttrib();
}

void OutlineSet::printSummary() const
{
	std::cout << outlines.size() << " outline(s), " << closedCount() << " closed";
	if (nmPerPixel > 0) std::cout << ", " << nmPerPixel << " nm/pixel";
	std::cout << std::endl;
	for (size_t i = 0; i < outlines.size(); i++)
	{
		const Outline& o = outlines[i];
		std::cout << "  #" << (i + 1) << ": " << o.points.size() << " points, "
			<< o.spikes.size() << " spikes" << (o.closed ? "" : " (open)") << std::endl;
	}
}
