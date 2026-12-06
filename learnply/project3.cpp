#include "project3.h"
#include <cmath>
#include <cstdio>
#include <algorithm>
#include "GL/glew.h"
#include "GL/freeglut.h"

// tolerance for roots on the cell boundary
static const double kParamTol = 1e-9;

const char* singularityName(SINGULARITY_TYPE type)
{
	switch (type) {
	case SINGULARITY_TYPE::SINK:       return "SINK";
	case SINGULARITY_TYPE::SOURCE:     return "SOURCE";
	case SINGULARITY_TYPE::SADDLE:     return "SADDLE";
	case SINGULARITY_TYPE::FOCUS:      return "FOCUS";
	case SINGULARITY_TYPE::CENTER:     return "CENTER";
	case SINGULARITY_TYPE::DEGENERATE: return "DEGENERATE";
	}
	return "?";
}


VectorTopology::VectorTopology(Polyhedron* poly) {

	m_poly = poly;
	buildCellLookup();
	calcSingulars();

}

VectorTopology::~VectorTopology() {
	singulars.clear();
}



void VectorTopology::getQuadValues(Quad* quad,
	double& x1, double& x2,
	double& y1, double& y2,
	icVector2& v11, icVector2& v12, icVector2& v21, icVector2& v22)
{
	x1 = y1 = INFINITY;
	x2 = y2 = -INFINITY;
	for (int j = 0; j < 4; j++)
	{
		if (quad->verts[j]->x < x1)
			x1 = quad->verts[j]->x;
		if (quad->verts[j]->y < y1)
			y1 = quad->verts[j]->y;
		if (quad->verts[j]->x > x2)
			x2 = quad->verts[j]->x;
		if (quad->verts[j]->y > y2)
			y2 = quad->verts[j]->y;
	}
	for (int j = 0; j < 4; j++)
	{
		if (quad->verts[j]->x == x1 && quad->verts[j]->y == y1)
			v11 = icVector2(quad->verts[j]->vx, quad->verts[j]->vy);
		else if (quad->verts[j]->x == x1 && quad->verts[j]->y == y2)
			v12 = icVector2(quad->verts[j]->vx, quad->verts[j]->vy);
		else if (quad->verts[j]->x == x2 && quad->verts[j]->y == y1)
			v21 = icVector2(quad->verts[j]->vx, quad->verts[j]->vy);
		else
			v22 = icVector2(quad->verts[j]->vx, quad->verts[j]->vy);
	}
}


// find all singularities
void VectorTopology::calcSingulars() {

	singulars.clear();
	zeroCells = 0;


	for (int i = 0; i < m_poly->nquads; i++) {

		std::vector<Singularity> found;
		getSingularities(m_poly->qlist[i], found);

		// skip duplicates on shared edges
		for (const Singularity& s : found) {
			bool duplicate = false;
			for (const Singularity& o : singulars) {
				if (std::fabs(s.loc.x - o.loc.x) < 1e-6 * cellSize &&
					std::fabs(s.loc.y - o.loc.y) < 1e-6 * cellSize) {
					duplicate = true;
					break;
				}
			}
			if (!duplicate)
				singulars.push_back(s);
		}
	}

	// sphere size relative to the domain
	sphereRadius = (m_poly->radius > 0) ? 0.015 * m_poly->radius : 0.15;

	std::cout << "Number of singularities found: " << singulars.size() << std::endl;
	for (const Singularity& s : singulars) {
		const char* stability = "";
		if (s.type == SINGULARITY_TYPE::FOCUS)
			stability = s.trace > 0 ? " (repelling)" : " (attracting)";
		printf("  %-10s%-13s at (%8.4f, %8.4f)  det=%9.4g  tr=%9.4g  disc=%9.4g\n",
			singularityName(s.type), stability, s.loc.x, s.loc.y, s.det, s.trace, s.discriminant);
	}
	if (zeroCells > 0)
		std::cout << "  note: " << zeroCells << " cell(s) where the field is identically zero or its zero set is a curve "
		<< "(non-isolated singularities, skipped)" << std::endl;
	fflush(stdout);
}


// find zeros of the bilinear field in one quad
int VectorTopology::getSingularities(Quad* quad, std::vector<Singularity>& found) {

	double x1, x2, y1, y2;
	icVector2 v11, v12, v21, v22;

	getQuadValues(quad, x1, x2, y1, y2, v11, v12, v21, v22);

	const double dx = x2 - x1;
	const double dy = y2 - y1;
	if (dx <= 0 || dy <= 0)
		return 0;

	const double a00 = v11.x;
	const double a10 = v21.x - v11.x;
	const double a01 = v12.x - v11.x;
	const double a11 = v11.x - v21.x - v12.x + v22.x;

	const double b00 = v11.y;
	const double b10 = v21.y - v11.y;
	const double b01 = v12.y - v11.y;
	const double b11 = v11.y - v21.y - v12.y + v22.y;

	// eliminate t -> quadratic in s
	const double qa = b10 * a11 - b11 * a10;
	const double qb = b00 * a11 + b10 * a01 - b01 * a10 - b11 * a00;
	const double qc = b00 * a01 - b01 * a00;

	const double qscale = std::max({ std::fabs(qa), std::fabs(qb), std::fabs(qc) });
	if (qscale == 0.0) {
		// degenerate cell (zero is not isolated)
		const double cornerMax = std::max({ length(v11), length(v12), length(v21), length(v22) });
		bool hasZero = (cornerMax == 0.0);
		if (!hasZero) {
			hasZero = (std::min({ v11.x, v12.x, v21.x, v22.x }) <= 0 && std::max({ v11.x, v12.x, v21.x, v22.x }) >= 0 &&
				std::min({ v11.y, v12.y, v21.y, v22.y }) <= 0 && std::max({ v11.y, v12.y, v21.y, v22.y }) >= 0);
		}
		if (hasZero)
			zeroCells++;
		return 0;
	}

	std::vector<double> s_values = solveQuadratic(qa / qscale, qb / qscale, qc / qscale);

	const double cornerMax = std::max({ length(v11), length(v12), length(v21), length(v22) });
	int nFound = 0;

	for (double s : s_values) {

		if (!(s >= -kParamTol && s <= 1.0 + kParamTol))
			continue;
		s = std::min(1.0, std::max(0.0, s));

		// solve for t
		const double fDen = a01 + a11 * s;
		const double gDen = b01 + b11 * s;
		double t;
		if (std::fabs(fDen) >= std::fabs(gDen)) {
			if (fDen == 0.0) continue;
			t = -(a00 + a10 * s) / fDen;
		}
		else {
			t = -(b00 + b10 * s) / gDen;
		}

		if (!(t >= -kParamTol && t <= 1.0 + kParamTol))
			continue;
		t = std::min(1.0, std::max(0.0, t));

		// check the field is zero here
		const double rx = a00 + a10 * s + a01 * t + a11 * s * t;
		const double ry = b00 + b10 * s + b01 * t + b11 * s * t;
		if (std::sqrt(rx * rx + ry * ry) > 1e-6 * cornerMax)
			continue;

		Singularity singularity{};
		singularity.loc = icVector2(x1 + s * dx, y1 + t * dy);
		singularity.quadIndex = quad->index;

		// Jacobian
		singularity.jac[0][0] = (a10 + a11 * t) / dx;
		singularity.jac[0][1] = (a01 + a11 * s) / dy;
		singularity.jac[1][0] = (b10 + b11 * t) / dx;
		singularity.jac[1][1] = (b01 + b11 * s) / dy;

		classify(singularity);

		found.push_back(singularity);
		nFound++;
	}

	return nFound;
}


// classify by det / trace of the Jacobian
void VectorTopology::classify(Singularity& s)
{
	const double j00 = s.jac[0][0], j01 = s.jac[0][1];
	const double j10 = s.jac[1][0], j11 = s.jac[1][1];

	s.det = j00 * j11 - j01 * j10;
	s.trace = j00 + j11;
	s.discriminant = s.trace * s.trace - 4.0 * s.det;

	const double normJ2 = j00 * j00 + j01 * j01 + j10 * j10 + j11 * j11;

	if (normJ2 == 0.0 || std::fabs(s.det) <= 1e-10 * normJ2) {
		s.type = SINGULARITY_TYPE::DEGENERATE;
	}
	else if (s.det < 0.0) {
		s.type = SINGULARITY_TYPE::SADDLE;
	}
	else if (s.discriminant < 0.0) {
		if (std::fabs(s.trace) <= 1e-4 * std::sqrt(s.det))
			s.type = SINGULARITY_TYPE::CENTER;
		else
			s.type = SINGULARITY_TYPE::FOCUS;
	}
	else {
		s.type = (s.trace > 0.0) ? SINGULARITY_TYPE::SOURCE : SINGULARITY_TYPE::SINK;
	}
}


std::vector<double> VectorTopology::solveQuadratic(
	double a, double b, double c)
{
	const double eps = 1e-12;

	// case: linear equation
	if (std::abs(a) < eps) {
		if (std::abs(b) < eps)
			return {};

		return { -c / b };
	}

	double disc = b * b - 4.0 * a * c;
	//
	// no real sln
	if (disc < 0.0)
		return {};

	// repeated root
	if (disc == 0.0)
		return { -b / (2.0 * a) };

	double sqrtDisc = std::sqrt(disc);

	// stable quadratic formula
	double q = -0.5 * (b + std::copysign(sqrtDisc, b));

	double x1 = q / a;
	double x2 = c / q;


	return { x1, x2 };
}

// drawing
void VectorTopology::drawSingulars() {

	for (const Singularity& singular : singulars) {

		const icVector2& loc = singular.loc;
		const double z = 0.0;
		const double r = sphereRadius;

		switch (singular.type) {

		case SINGULARITY_TYPE::SINK:
			drawSphere(loc.x, loc.y, z, r, 0.0, 0.0, 1.0);
			break;
		case SINGULARITY_TYPE::SOURCE:
			drawSphere(loc.x, loc.y, z, r, 1.0, 0.0, 0.0);
			break;
		case SINGULARITY_TYPE::SADDLE:
			drawSphere(loc.x, loc.y, z, r, 1.0, 0.0, 1.0);
			break;
		case SINGULARITY_TYPE::FOCUS:
			drawSphere(loc.x, loc.y, z, r, 0.0, 1.0, 0.0);
			break;
		case SINGULARITY_TYPE::CENTER:
			drawSphere(loc.x, loc.y, z, r, 1.0, 0.65, 0.0);
			break;
		default:
			drawSphere(loc.x, loc.y, z, r, 0.5, 0.5, 0.5);
			break;
		}
	}
}


// streamlines

void VectorTopology::buildCellLookup()
{
	gridX.clear(); gridY.clear(); cellQuad.clear();
	structured = false;
	maxSpeed = 0.0;

	if (m_poly->nverts == 0 || m_poly->nquads == 0)
		return;

	std::vector<double> xs, ys;
	for (int i = 0; i < m_poly->nverts; i++) {
		Vertex* v = m_poly->vlist[i];
		xs.push_back(v->x);
		ys.push_back(v->y);
		maxSpeed = std::max(maxSpeed, std::sqrt(v->vx * v->vx + v->vy * v->vy));
	}

	auto uniqueSorted = [](std::vector<double>& a) {
		std::sort(a.begin(), a.end());
		const double tol = 1e-9 * std::max(1.0, std::fabs(a.back() - a.front()));
		std::vector<double> u;
		for (double v : a)
			if (u.empty() || v - u.back() > tol)
				u.push_back(v);
		a.swap(u);
	};
	uniqueSorted(xs);
	uniqueSorted(ys);
	gridX = xs;
	gridY = ys;

	const int nx = (int)gridX.size() - 1;
	const int ny = (int)gridY.size() - 1;
	if (nx < 1 || ny < 1)
		return;

	cellQuad.assign((size_t)nx * ny, nullptr);
	int filled = 0;
	for (int q = 0; q < m_poly->nquads; q++) {
		double x1, x2, y1, y2;
		icVector2 a, b, c, d;
		getQuadValues(m_poly->qlist[q], x1, x2, y1, y2, a, b, c, d);
		int i = (int)(std::lower_bound(gridX.begin(), gridX.end(), x1 - 1e-9 * cellSize) - gridX.begin());
		int j = (int)(std::lower_bound(gridY.begin(), gridY.end(), y1 - 1e-9 * cellSize) - gridY.begin());
		if (i < nx && j < ny && !cellQuad[(size_t)j * nx + i]) {
			cellQuad[(size_t)j * nx + i] = m_poly->qlist[q];
			filled++;
		}
		if (q == 0)
			cellSize = std::max(x2 - x1, y2 - y1);
	}
	structured = (filled == nx * ny && filled == m_poly->nquads);
	if (!structured)
		std::cout << "VectorTopology: mesh is not a full rectilinear grid, using slow point location" << std::endl;
}


Quad* VectorTopology::locateQuad(double x, double y)
{
	if (gridX.size() < 2 || gridY.size() < 2)
		return nullptr;
	if (x < gridX.front() || x > gridX.back() || y < gridY.front() || y > gridY.back())
		return nullptr;

	if (structured) {
		const int nx = (int)gridX.size() - 1;
		const int ny = (int)gridY.size() - 1;
		int i = (int)(std::upper_bound(gridX.begin(), gridX.end(), x) - gridX.begin()) - 1;
		int j = (int)(std::upper_bound(gridY.begin(), gridY.end(), y) - gridY.begin()) - 1;
		i = std::max(0, std::min(i, nx - 1));
		j = std::max(0, std::min(j, ny - 1));
		return cellQuad[(size_t)j * nx + i];
	}

	// fallback: linear search
	for (int q = 0; q < m_poly->nquads; q++) {
		double x1, x2, y1, y2;
		icVector2 a, b, c, d;
		getQuadValues(m_poly->qlist[q], x1, x2, y1, y2, a, b, c, d);
		if (x >= x1 && x <= x2 && y >= y1 && y <= y2)
			return m_poly->qlist[q];
	}
	return nullptr;
}


bool VectorTopology::sampleField(double x, double y, icVector2& v)
{
	Quad* quad = locateQuad(x, y);
	if (!quad)
		return false;

	double x1, x2, y1, y2;
	icVector2 v11, v12, v21, v22;
	getQuadValues(quad, x1, x2, y1, y2, v11, v12, v21, v22);

	const double s = (x - x1) / (x2 - x1);
	const double t = (y - y1) / (y2 - y1);

	v.x = v11.x * (1 - s) * (1 - t) + v21.x * s * (1 - t) + v12.x * (1 - s) * t + v22.x * s * t;
	v.y = v11.y * (1 - s) * (1 - t) + v21.y * s * (1 - t) + v12.y * (1 - s) * t + v22.y * s * t;
	return true;
}


// trace a streamline with RK4
std::vector<icVector2> VectorTopology::trace(icVector2 seed, double dirSign, int ignoreSingular,
	const std::function<bool(const icVector2&)>& stopFn, int maxSteps)
{
	std::vector<icVector2> pts;
	const double h = 0.2 * cellSize;
	const double stall = 1e-6 * (maxSpeed > 0 ? maxSpeed : 1.0);

	auto dir = [&](const icVector2& p, icVector2& d) -> bool {
		icVector2 v;
		if (!sampleField(p.x, p.y, v))
			return false;
		double m = length(v);
		if (m < stall)
			return false;
		d = icVector2(dirSign * v.x / m, dirSign * v.y / m);
		return true;
	};

	icVector2 p = seed;
	icVector2 k1;
	if (!dir(p, k1))
		return pts;
	pts.push_back(p);

	for (int step = 0; step < maxSteps; step++) {

		icVector2 k2, k3, k4;
		if (!dir(p, k1)) break;
		if (!dir(p + (0.5 * h) * k1, k2) || !dir(p + (0.5 * h) * k2, k3) || !dir(p + h * k3, k4)) {
			// left the domain mid-step
			icVector2 q = p + h * k1, tmp;
			if (sampleField(q.x, q.y, tmp))
				pts.push_back(q);
			break;
		}

		icVector2 next = p + (h / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4);

		// stop at a singularity
		bool hitSingular = false;
		for (int si = 0; si < (int)singulars.size(); si++) {
			if (si == ignoreSingular && step < 10)
				continue;
			icVector2 d = next - singulars[si].loc;
			if (length(d) < 0.6 * h) {
				pts.push_back(singulars[si].loc);
				hitSingular = true;
				break;
			}
		}
		if (hitSingular)
			break;

		// closed orbit
		if (step > 20 && length(next - seed) < 0.5 * h) {
			pts.push_back(seed);
			break;
		}

		if (stopFn && stopFn(next))
			break;

		pts.push_back(next);
		p = next;
	}

	return pts;
}


PolyLine VectorTopology::toPolyLine(const std::vector<icVector2>& pts)
{
	PolyLine pl;
	for (size_t i = 1; i < pts.size(); i++)
		pl.push_back(LineSegment(pts[i - 1].x, pts[i - 1].y, 0.0, pts[i].x, pts[i].y, 0.0));
	return pl;
}


bool VectorTopology::addStreamline(double x, double y)
{
	icVector2 v;
	if (!sampleField(x, y, v)) {
		std::cout << "Streamline: (" << x << ", " << y << ") is outside the domain" << std::endl;
		return false;
	}

	std::vector<icVector2> fwd = trace(icVector2(x, y), +1.0);
	std::vector<icVector2> bwd = trace(icVector2(x, y), -1.0);

	// join backward and forward parts
	std::vector<icVector2> pts(bwd.rbegin(), bwd.rend());
	if (!pts.empty() && !fwd.empty())
		pts.pop_back();
	pts.insert(pts.end(), fwd.begin(), fwd.end());

	if (pts.size() < 2) {
		std::cout << "Streamline: seed (" << x << ", " << y << ") sits on a zero of the field" << std::endl;
		return false;
	}

	Streamline sl;
	sl.line = toPolyLine(pts);
	sl.R = 0.0f; sl.G = 0.0f; sl.B = 0.0f;
	sl.width = 2.5;
	userLines.push_back(sl);

	std::cout << "Streamline from (" << x << ", " << y << "): " << bwd.size() << " backward + "
		<< fwd.size() << " forward points" << std::endl;
	return true;
}


void VectorTopology::clearStreamlines()
{
	userLines.clear();
	evenLines.clear();
	showEvenlySpaced = false;
}


// separatrices from each saddle
void VectorTopology::computeSeparatrices()
{
	separatrixLines.clear();
	const double eps = 0.05 * cellSize;

	for (int si = 0; si < (int)singulars.size(); si++) {
		const Singularity& s = singulars[si];
		if (s.type != SINGULARITY_TYPE::SADDLE)
			continue;

		const double a = s.jac[0][0], b = s.jac[0][1];
		const double c = s.jac[1][0], d = s.jac[1][1];
		const double root = std::sqrt(std::max(0.0, s.discriminant));
		const double lambda[2] = { 0.5 * (s.trace + root), 0.5 * (s.trace - root) };

		for (int e = 0; e < 2; e++) {
			const double l = lambda[e];
			// eigenvector
			icVector2 ev;
			if (std::fabs(b) + std::fabs(l - a) >= std::fabs(c) + std::fabs(l - d))
				ev = icVector2(b, l - a);
			else
				ev = icVector2(l - d, c);
			if (length(ev) == 0.0)
				ev = (std::fabs(l - a) < std::fabs(l - d)) ? icVector2(1, 0) : icVector2(0, 1);
			normalize(ev);

			const bool outgoing = (l > 0);
			for (int sign = -1; sign <= 1; sign += 2) {
				icVector2 seed = s.loc + (sign * eps) * ev;
				std::vector<icVector2> pts = trace(seed, outgoing ? +1.0 : -1.0, si);
				pts.insert(pts.begin(), s.loc);

				Streamline sl;
				sl.line = toPolyLine(pts);
				if (outgoing) { sl.R = 0.9f; sl.G = 0.1f; sl.B = 0.1f; }   // red: outgoing
				else { sl.R = 0.1f; sl.G = 0.3f; sl.B = 0.95f; }  // blue: incoming
				sl.width = 3.0;
				separatrixLines.push_back(sl);
			}
		}
	}

	std::cout << "Separatrices: " << separatrixLines.size() << " curves from "
		<< separatrixLines.size() / 4 << " saddle(s)" << std::endl;
}


// evenly-spaced streamlines (Jobard-Lefer)
void VectorTopology::computeEvenlySpaced(double dsepCells)
{
	evenLines.clear();
	if (gridX.size() < 2)
		return;

	const double dsep = dsepCells * cellSize;
	const double dtest = 0.5 * dsep;
	const double x0 = gridX.front(), y0 = gridY.front();
	const int bx = std::max(1, (int)std::ceil((gridX.back() - x0) / dsep));
	const int by = std::max(1, (int)std::ceil((gridY.back() - y0) / dsep));

	std::vector<std::vector<std::pair<icVector2, int>>> bins((size_t)bx * by);
	auto binOf = [&](const icVector2& p, int& i, int& j) {
		i = std::max(0, std::min(bx - 1, (int)((p.x - x0) / dsep)));
		j = std::max(0, std::min(by - 1, (int)((p.y - y0) / dsep)));
	};
	auto isFree = [&](const icVector2& p, double dist, int ownLine) {
		int i, j;
		binOf(p, i, j);
		for (int jj = std::max(0, j - 1); jj <= std::min(by - 1, j + 1); jj++)
			for (int ii = std::max(0, i - 1); ii <= std::min(bx - 1, i + 1); ii++)
				for (const auto& e : bins[(size_t)jj * bx + ii])
					if (e.second != ownLine && length(e.first - p) < dist)
						return false;
		return true;
	};
	auto insertLine = [&](const std::vector<icVector2>& pts, int id) {
		for (const icVector2& p : pts) {
			int i, j;
			binOf(p, i, j);
			bins[(size_t)j * bx + i].push_back({ p, id });
		}
	};

	std::vector<std::vector<icVector2>> lines;

	// start from the separatrices
	if (showSeparatrices) {
		for (const Streamline& sl : separatrixLines) {
			std::vector<icVector2> pts;
			for (const LineSegment& ls : sl.line)
				pts.push_back(icVector2(ls.start.x, ls.start.y));
			if (!sl.line.empty())
				pts.push_back(icVector2(sl.line.back().end.x, sl.line.back().end.y));
			insertLine(pts, (int)lines.size());
			lines.push_back(pts);
		}
	}

	auto growFrom = [&](const icVector2& seed) -> bool {
		if (!isFree(seed, dsep, -1))
			return false;
		icVector2 v;
		if (!sampleField(seed.x, seed.y, v))
			return false;
		const int id = (int)lines.size();
		auto stop = [&](const icVector2& p) { return !isFree(p, dtest, id); };
		std::vector<icVector2> fwd = trace(seed, +1.0, -1, stop, 2000);
		std::vector<icVector2> bwd = trace(seed, -1.0, -1, stop, 2000);
		std::vector<icVector2> pts(bwd.rbegin(), bwd.rend());
		if (!pts.empty() && !fwd.empty())
			pts.pop_back();
		pts.insert(pts.end(), fwd.begin(), fwd.end());
		if (pts.size() < 4)
			return false;
		insertLine(pts, id);
		lines.push_back(pts);

		Streamline sl;
		sl.line = toPolyLine(pts);
		sl.R = sl.G = sl.B = 0.15f;
		sl.width = 1.5;
		evenLines.push_back(sl);
		return true;
	};

	// first seed
	if (lines.empty()) {
		icVector2 c(0.5 * (gridX.front() + gridX.back()), 0.5 * (gridY.front() + gridY.back()));
		if (!growFrom(c)) {
			for (int j = 1; j < 8 && lines.empty(); j++)
				for (int i = 1; i < 8 && lines.empty(); i++)
					growFrom(icVector2(gridX.front() + i / 8.0 * (gridX.back() - gridX.front()),
						gridY.front() + j / 8.0 * (gridY.back() - gridY.front())));
		}
	}

	const size_t maxLines = 3000;
	for (size_t li = 0; li < lines.size() && lines.size() < maxLines; li++) {
		const std::vector<icVector2> pts = lines[li];
		for (size_t k = 0; k + 1 < pts.size(); k++) {
			icVector2 t = pts[k + 1] - pts[k];
			if (length(t) == 0.0)
				continue;
			normalize(t);
			icVector2 n(-t.y, t.x);
			growFrom(pts[k] + dsep * n);
			growFrom(pts[k] - dsep * n);
		}
	}

	std::cout << "Evenly-spaced streamlines: " << evenLines.size() << " (dsep = " << dsep << ")" << std::endl;
}


void VectorTopology::drawStreamlines()
{
	// draw on top of the surface
	const GLboolean depthWasOn = glIsEnabled(GL_DEPTH_TEST);
	glDisable(GL_DEPTH_TEST);

	const float g = lightLines ? 0.92f : 0.0f;
	const float gEven = lightLines ? 0.75f : 0.15f;

	if (showEvenlySpaced)
		for (const Streamline& sl : evenLines)
			drawPolyLine(sl.line, sl.width, gEven, gEven, gEven);

	for (const Streamline& sl : userLines)
		drawPolyLine(sl.line, sl.width, g, g, g);

	if (showSeparatrices)
		for (const Streamline& sl : separatrixLines)
			drawPolyLine(sl.line, sl.width, sl.R, sl.G, sl.B);

	if (depthWasOn)
		glEnable(GL_DEPTH_TEST);
}
