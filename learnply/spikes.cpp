#include "spikes.h"
#include "polyhedron.h"
#include "outline.h"
#include "GL/freeglut.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <locale>
#include <random>
#include <sstream>

namespace {

constexpr int latitudeBands = 4;
constexpr int sectors = 8;
constexpr double pi = 3.14159265358979323846;
constexpr double headOffset = 0.86;
constexpr double headRadius = 0.24;
constexpr double stalkRadius = 0.105;

bool finite(const icVector3& v)
{
	return std::isfinite(v.x) && std::isfinite(v.y) && std::isfinite(v.z);
}

icVector3 unit(const icVector3& v)
{
	const double magnitude = length(v);
	icVector3 normal;
	if (magnitude > 0.0 && std::isfinite(magnitude)) {
		normal = v;
		normal /= magnitude;
	}
	return normal;
}

double clamp01(double value)
{
	return std::max(0.0, std::min(1.0, value));
}

double pointSegmentDistance2(const icVector3& point, const icVector3& a, const icVector3& b)
{
	const icVector3 edge = b - a;
	const double edge2 = dot(edge, edge);
	const double t = edge2 > 0.0 ? clamp01(dot(point - a, edge) / edge2) : 0.0;
	const icVector3 gap = point - (a + t * edge);
	return dot(gap, gap);
}

double segmentDistance2(const icVector3& a, const icVector3& b,
	const icVector3& c, const icVector3& d)
{
	const icVector3 u = b - a;
	const icVector3 v = d - c;
	const icVector3 w = a - c;
	const double uu = dot(u, u), vv = dot(v, v), uv = dot(u, v);
	const double uw = dot(u, w), vw = dot(v, w);
	const double det = uu * vv - uv * uv;
	if (det > 0.0) {
		const double s = (uv * vw - vv * uw) / det;
		const double t = (uu * vw - uv * uw) / det;
		if (s >= 0.0 && s <= 1.0 && t >= 0.0 && t <= 1.0) {
			const icVector3 gap = w + s * u - t * v;
			return dot(gap, gap);
		}
	}
	// Parallel segments or an unconstrained minimum outside either segment.
	return std::min({pointSegmentDistance2(a, c, d), pointSegmentDistance2(b, c, d),
		pointSegmentDistance2(c, a, b), pointSegmentDistance2(d, a, b)});
}

int sectorFor(double x, double z)
{
	double angle = std::atan2(z, x);
	if (angle < 0.0)
		angle += 2.0 * pi;
	return std::min(sectors - 1, static_cast<int>(angle * sectors / (2.0 * pi)));
}

int spherePatch(const icVector3& normal)
{
	const int band = std::min(latitudeBands - 1,
		static_cast<int>(clamp01(0.5 * (normal.y + 1.0)) * latitudeBands));
	return band * sectors + sectorFor(normal.x, normal.z);
}

struct MeshTriangle
{
	std::array<icVector3, 3> points;
	std::array<icVector3, 3> normals;
	icVector3 faceNormal;
	int patch;
	double area;
};

template<class Visit>
void visitSurfaceTriangles(const TriMesh& mesh, const icVector3& center, Visit visit)
{
	for (size_t i = 0; i + 2 < mesh.tris.size(); i += 3) {
		MeshTriangle triangle{};
		bool valid = true;
		for (size_t k = 0; k < 3; ++k) {
			const size_t id = static_cast<size_t>(mesh.tris[i + k]);
			if (id >= mesh.verts.size() || !finite(mesh.verts[id])) {
				valid = false;
				break;
			}
			triangle.points[k] = mesh.verts[id];
			if (id < mesh.normals.size())
				triangle.normals[k] = unit(mesh.normals[id]);
		}
		if (!valid)
			continue;
		const auto& p = triangle.points;
		const icVector3 areaNormal = cross(p[1] - p[0], p[2] - p[0]);
		triangle.area = 0.5 * length(areaNormal);
		if (!(triangle.area > 0.0) || !std::isfinite(triangle.area))
			continue;
		// Step 4 stores outward, counter-clockwise triangles. Keep directions
		// in the local outward hemisphere even at a sharp or collapsed edge.
		triangle.faceNormal = unit(areaNormal);
		for (icVector3& normal : triangle.normals) {
			if (dot(normal, triangle.faceNormal) <= 0.0)
				normal = triangle.faceNormal;
		}
		const icVector3 centroid = (p[0] + p[1] + p[2]) * (1.0 / 3.0) - center;
		triangle.patch = spherePatch(unit(icVector3(centroid.x, centroid.z, centroid.y)));
		visit(triangle);
	}
}

template<class Visit>
void visitSurfaceTriangles(const Polyhedron* mesh, Visit visit)
{
	if (!mesh || !mesh->qlist)
		return;

	// Use the course mesh's quad diagonal, including on nonplanar quads.
	const int corners[2][3] = {{0, 1, 2}, {0, 2, 3}};
	for (int face = 0; face < mesh->nquads; ++face) {
		const Quad* quad = mesh->qlist[face];
		if (!quad)
			continue;
		for (const auto& corner : corners) {
			MeshTriangle triangle{};
			bool valid = true;
			for (int i = 0; i < 3; ++i) {
				const Vertex* vertex = quad->verts[corner[i]];
				if (!vertex) {
					valid = false;
					break;
				}
				triangle.points[i].set(vertex->x, vertex->y, vertex->z);
				triangle.normals[i] = unit(vertex->normal);
				valid = valid && finite(triangle.points[i]);
			}
			if (!valid)
				continue;
			const auto& p = triangle.points;
			const icVector3 areaNormal = cross(p[1] - p[0], p[2] - p[0]);
			const double twiceArea = length(areaNormal);
			if (!(twiceArea > 0.0) || !std::isfinite(twiceArea))
				continue;
			triangle.patch = face;
			triangle.area = 0.5 * twiceArea;
			triangle.faceNormal = unit(areaNormal);
			const icVector3 normalSum = triangle.normals[0] + triangle.normals[1] + triangle.normals[2];
			double orientation = dot(triangle.faceNormal, normalSum);
			if (orientation == 0.0)
				orientation = dot(triangle.faceNormal, unit(quad->normal));
			if (orientation < 0.0)
				triangle.faceNormal *= -1.0;
			for (icVector3& normal : triangle.normals) {
				if (dot(normal, triangle.faceNormal) <= 0.0)
					normal = triangle.faceNormal;
			}
			visit(triangle);
		}
	}
}

template<class Sample>
std::vector<Spike> placeSpikes(int count, double minDist, double displayLength, Sample sample)
{
	std::vector<Spike> spikes;
	if (count <= 0 || !(minDist >= 0.0) || !std::isfinite(minDist) ||
		!(displayLength > 0.0) || !std::isfinite(displayLength))
		return spikes;

	// Hard and no-progress limits keep impossible packing requests interactive.
	const int attempts = 400 + 80 * std::min(count, 220);
	const double minDist2 = minDist * minDist;
	for (int attempt = 0, stalled = 0;
		attempt < attempts && stalled < 1400 && static_cast<int>(spikes.size()) < count;
		++attempt, ++stalled) {
		const Spike candidate = sample();
		if (!finite(candidate.pos) || dot(candidate.dir, candidate.dir) == 0.0)
			continue;
		bool blocked = false;
		for (const Spike& existing : spikes) {
			const icVector3 gap = candidate.pos - existing.pos;
			if (dot(gap, gap) < minDist2 || spikesOverlap(candidate, existing, displayLength)) {
				blocked = true;
				break;
			}
		}
		if (!blocked) {
			spikes.push_back(candidate);
			stalled = -1;
		}
	}
	return spikes;
}

void addImageMark(SpikeHistogram& histogram, double x, double y)
{
	if (std::isfinite(x) && std::isfinite(y) && (x != 0.0 || y != 0.0))
		++histogram[sectorFor(x, -y)].count;
}

void drawVertex(const icVector3& point, const icVector3& normal)
{
	glNormal3dv(normal.entry);
	glVertex3dv(point.entry);
}

void patchColor(const SpikeHistogram& histogram, int index, double peak)
{
	const auto color = spikeDensityColor(histogram[index].density(), peak);
	glColor3fv(color.data());
}

} // namespace

double spikeDisplayLength(double surfaceRadius)
{
	return 0.22 * surfaceRadius;
}

bool spikesOverlap(const Spike& a, const Spike& b, double length)
{
	// A capsule bounds each stalk and a sphere bounds each rendered head.
	const icVector3 bases = a.pos - b.pos;
	const double bound = 2.0 * (headOffset + headRadius) * length;
	if (dot(bases, bases) > bound * bound)
		return false;
	const icVector3 tipA = a.pos + (headOffset * length) * a.dir;
	const icVector3 tipB = b.pos + (headOffset * length) * b.dir;
	const icVector3 tips = tipA - tipB;
	const double headGap = 2.0 * headRadius * length;
	const double stalkGap = 2.0 * stalkRadius * length;
	const double mixedGap = (headRadius + stalkRadius) * length;
	return dot(tips, tips) <= headGap * headGap ||
		pointSegmentDistance2(tipA, b.pos, tipB) <= mixedGap * mixedGap ||
		pointSegmentDistance2(tipB, a.pos, tipA) <= mixedGap * mixedGap ||
		segmentDistance2(a.pos, tipA, b.pos, tipB) <= stalkGap * stalkGap;
}

std::vector<Spike> placeOnSphere(int count, double radius, double minDist, unsigned seed)
{
	// Draw random points uniformly by surface area, with the radial unit normal.
	std::mt19937 random(seed);
	std::uniform_real_distribution<double> sample(0.0, 1.0);
	return placeSpikes(count, minDist, spikeDisplayLength(radius), [&] {
		const double y = 2.0 * sample(random) - 1.0;
		const double angle = 2.0 * pi * sample(random);
		const double ring = std::sqrt(1.0 - y * y);
		const icVector3 normal(ring * std::cos(angle), y, ring * std::sin(angle));
		return Spike{radius * normal, normal, spherePatch(normal)};
	});
}

bool spikeMeshFrame(const Polyhedron* mesh, icVector3& center, double& radius)
{
	radius = 0.0;
	center.set(0.0);
	if (!mesh || !mesh->vlist || mesh->nverts <= 0)
		return false;
	const double infinity = std::numeric_limits<double>::infinity();
	icVector3 low(infinity), high(-infinity);
	for (int i = 0; i < mesh->nverts; ++i) {
		const Vertex* vertex = mesh->vlist[i];
		if (!vertex || !finite(icVector3(vertex->x, vertex->y, vertex->z)))
			continue;
		const icVector3 point(vertex->x, vertex->y, vertex->z);
		for (int k = 0; k < 3; ++k) {
			low.entry[k] = std::min(low.entry[k], point.entry[k]);
			high.entry[k] = std::max(high.entry[k], point.entry[k]);
		}
	}
	if (!finite(low) || !finite(high))
		return false;
	center = 0.5 * low + 0.5 * high;
	for (int i = 0; i < mesh->nverts; ++i) {
		const Vertex* vertex = mesh->vlist[i];
		if (vertex && finite(icVector3(vertex->x, vertex->y, vertex->z)))
			radius = std::max(radius, length(icVector3(vertex->x, vertex->y, vertex->z) - center));
	}
	return radius > 0.0 && std::isfinite(radius);
}

bool spikeMeshFrame(const TriMesh& mesh, icVector3& center, double& radius)
{
	radius = 0.0;
	center.set(0.0);
	const double infinity = std::numeric_limits<double>::infinity();
	icVector3 low(infinity), high(-infinity);
	for (const auto& point : mesh.verts) {
		if (!finite(point))
			continue;
		for (int k = 0; k < 3; ++k) {
			low.entry[k] = std::min(low.entry[k], point.entry[k]);
			high.entry[k] = std::max(high.entry[k], point.entry[k]);
		}
	}
	if (mesh.tris.size() < 3 || !finite(low) || !finite(high))
		return false;
	center = 0.5 * low + 0.5 * high;
	for (const auto& point : mesh.verts) {
		if (finite(point))
			radius = std::max(radius, length(point - center));
	}
	return radius > 0.0 && std::isfinite(radius);
}

template<class VisitTriangles>
static std::vector<Spike> placeOnTriangles(int count, double radius, double minDist,
	unsigned seed, VisitTriangles visitTriangles)
{
	// Pick triangles by area and use barycentric weights for positions and normals.
	std::vector<MeshTriangle> triangles;
	std::vector<double> cumulativeArea;
	double area = 0.0;
	visitTriangles([&](const MeshTriangle& triangle) {
		triangles.push_back(triangle);
		area += triangle.area;
		cumulativeArea.push_back(area);
	});
	if (area <= 0.0 || !std::isfinite(area))
		return {};
	std::mt19937 random(seed);
	std::uniform_real_distribution<double> sample(0.0, 1.0);
	return placeSpikes(count, minDist, spikeDisplayLength(radius), [&] {
		const auto choice = std::upper_bound(cumulativeArea.begin(), cumulativeArea.end(), sample(random) * area);
		const size_t index = std::min(triangles.size() - 1,
			static_cast<size_t>(choice - cumulativeArea.begin()));
		const MeshTriangle& triangle = triangles[index];
		const double root = std::sqrt(sample(random));
		const double r = sample(random);
		const double a = 1.0 - root, b = root * (1.0 - r), c = root * r;
		const auto& p = triangle.points;
		const auto& n = triangle.normals;
		return Spike{a * p[0] + b * p[1] + c * p[2], unit(a * n[0] + b * n[1] + c * n[2]), triangle.patch};
	});
}

std::vector<Spike> placeOnMesh(Polyhedron* mesh, int count, double minDist, unsigned seed)
{
	icVector3 center;
	double radius;
	if (count <= 0 || !spikeMeshFrame(mesh, center, radius))
		return {};
	return placeOnTriangles(count, radius, minDist, seed, [&](auto add) {
		visitSurfaceTriangles(mesh, add);
	});
}

std::vector<Spike> placeOnMesh(const TriMesh& mesh, int count, double minDist, unsigned seed)
{
	icVector3 center;
	double radius;
	if (count <= 0 || !spikeMeshFrame(mesh, center, radius))
		return {};
	return placeOnTriangles(count, radius, minDist, seed, [&](auto add) {
		visitSurfaceTriangles(mesh, center, add);
	});
}

void drawSpikes(const std::vector<Spike>& spikes, double length)
{
	// Draw the stalk and head with the sizes used in spikesOverlap().
	if (!(length > 0.0) || !std::isfinite(length))
		return;
	const icVector3 localUp(0.0, 0.0, 1.0);
	for (const Spike& spike : spikes) {
		const icVector3 axis = cross(localUp, spike.dir);
		const double cosine = std::max(-1.0, std::min(1.0, spike.dir.z));
		glPushMatrix();
		glTranslated(spike.pos.x, spike.pos.y, spike.pos.z);
		if (dot(axis, axis) > 0.0)
			glRotated(std::acos(cosine) * 180.0 / pi, axis.x, axis.y, axis.z);
		else if (cosine < 0.0)
			glRotated(180.0, 1.0, 0.0, 0.0);
		glColor3f(0.83f, 0.32f, 0.25f);
		glutSolidCylinder(stalkRadius * length, headOffset * length, 9, 1);
		glTranslated(0.0, 0.0, headOffset * length);
		glColor3f(1.0f, 0.54f, 0.37f);
		glScalef(1.0f, 1.0f, 0.72f);
		glutSolidSphere(headRadius * length, 12, 8);
		glPopMatrix();
	}
}

double SpikePatch::density() const
{
	return measure > 0.0 ? count / measure : 0.0;
}

SpikeHistogram sphereSpikeHistogram(const std::vector<Spike>& spikes, double radius)
{
	if (!(radius > 0.0) || !std::isfinite(radius))
		return {};
	SpikeHistogram result(latitudeBands * sectors);
	for (SpikePatch& patch : result)
		patch.measure = 4.0 * pi * radius * radius / result.size();
	for (const Spike& spike : spikes) {
		const icVector3 normal = unit(spike.pos);
		if (dot(normal, normal) > 0.0)
			++result[spherePatch(normal)].count;
	}
	return result;
}

SpikeHistogram meshSpikeHistogram(const Polyhedron* mesh, const std::vector<Spike>& spikes)
{
	if (!mesh || mesh->nquads <= 0)
		return {};
	SpikeHistogram result(mesh->nquads);
	visitSurfaceTriangles(mesh, [&](const MeshTriangle& triangle) {
		result[triangle.patch].measure += triangle.area;
	});
	for (const Spike& spike : spikes) {
		if (spike.patch >= 0 && static_cast<size_t>(spike.patch) < result.size() &&
			result[spike.patch].measure > 0.0)
			++result[spike.patch].count;
	}
	return result;
}

SpikeHistogram imageSpikeHistogram()
{
	SpikeHistogram result(sectors);
	for (SpikePatch& patch : result)
		patch.measure = 2.0 * pi / sectors;
	return result;
}

SpikeHistogram meshSpikeHistogram(const TriMesh& mesh, const std::vector<Spike>& spikes)
{
	icVector3 center;
	double radius;
	if (!spikeMeshFrame(mesh, center, radius))
		return {};
	SpikeHistogram result(latitudeBands * sectors);
	visitSurfaceTriangles(mesh, center, [&](const MeshTriangle& triangle) {
		result[triangle.patch].measure += triangle.area;
	});
	for (const Spike& spike : spikes) {
		if (spike.patch >= 0 && static_cast<size_t>(spike.patch) < result.size() &&
			result[spike.patch].measure > 0.0)
			++result[spike.patch].count;
	}
	return result;
}

void addSpikeMarks(SpikeHistogram& histogram, const std::vector<SpikeMark>& marks,
	const icVector2& outlineCenter)
{
	if (histogram.size() != sectors)
		histogram = imageSpikeHistogram();
	for (const SpikeMark& mark : marks)
		addImageMark(histogram, mark.pos.x - outlineCenter.x, mark.pos.y - outlineCenter.y);
}

void addAlignedSpikeMarks(SpikeHistogram& histogram, const std::vector<icVector2>& marks)
{
	if (histogram.size() != sectors)
		histogram = imageSpikeHistogram();
	for (const icVector2& mark : marks)
		addImageMark(histogram, mark.x, -mark.y);
}

bool readSpikeMarks(std::istream& input, SpikeHistogram& histogram, std::string& error)
{
	SpikeHistogram result = imageSpikeHistogram();
	std::string line;
	bool firstRecord = true;
	int lineNumber = 0;
	while (std::getline(input, line)) {
		++lineNumber;
		const size_t first = line.find_first_not_of(" \t\r");
		if (first == std::string::npos || line[first] == '#')
			continue;
		const bool header = firstRecord &&
			line.substr(first, line.find_last_not_of(" \t\r") - first + 1) == "center_x,center_y,x,y";
		firstRecord = false;
		if (header)
			continue;
		std::istringstream row(line);
		row.imbue(std::locale::classic());
		double cx, cy, x, y;
		char comma1, comma2, comma3;
		if (!(row >> cx >> comma1 >> cy >> comma2 >> x >> comma3 >> y) ||
			comma1 != ',' || comma2 != ',' || comma3 != ',' || !(row >> std::ws).eof() ||
			!std::isfinite(cx) || !std::isfinite(cy) || !std::isfinite(x) || !std::isfinite(y) ||
			!std::isfinite(x - cx) || !std::isfinite(y - cy)) {
			error = "Expected finite center_x,center_y,x,y values on line " + std::to_string(lineNumber);
			return false;
		}
		addImageMark(result, x - cx, y - cy);
	}
	if (!input.eof() || input.bad()) {
		error = "Could not finish reading spike marks";
		return false;
	}
	histogram = result;
	error.clear();
	return true;
}

SpikeHistogram syntheticSpikeMarks()
{
	// Artificial sample with known sector counts for demonstrating the histogram.
	SpikeHistogram result = imageSpikeHistogram();
	std::vector<SpikeMark> marks;
	const icVector2 center(100.0, 100.0);
	const int counts[sectors] = {1, 6, 12, 8, 3, 0, 2, 4};
	for (int sector = 0; sector < sectors; ++sector) {
		for (int i = 0; i < counts[sector]; ++i) {
			const double angle = (sector + (i + 1.0) / (counts[sector] + 1.0)) * 2.0 * pi / sectors;
			marks.push_back({icVector2(center.x + 50.0 * std::cos(angle), center.y - 50.0 * std::sin(angle)), icVector2()});
		}
	}
	addSpikeMarks(result, marks, center);
	return result;
}

double peakSpikeDensity(const SpikeHistogram& histogram)
{
	double peak = 0.0;
	for (const auto& patch : histogram)
		peak = std::max(peak, patch.density());
	return peak;
}

std::array<float, 3> spikeDensityColor(double density, double maximum)
{
	// Viridis samples from low to high. The surface and legend use this same ramp.
	const std::array<float, 3> colors[] = {{0.267f, 0.005f, 0.329f}, {0.230f, 0.322f, 0.546f},
		{0.128f, 0.567f, 0.551f}, {0.369f, 0.789f, 0.383f}, {0.993f, 0.906f, 0.144f}};
	const double step = (maximum > 0.0 ? clamp01(density / maximum) : 0.0) * 4.0;
	const int low = std::min(static_cast<int>(step), 3);
	const float mix = static_cast<float>(step - low);
	return {{colors[low][0] + mix * (colors[low + 1][0] - colors[low][0]),
		colors[low][1] + mix * (colors[low + 1][1] - colors[low][1]),
		colors[low][2] + mix * (colors[low + 1][2] - colors[low][2])}};
}

void drawSpikeSphere(double radius, const SpikeHistogram* histogram, bool projectedMarks)
{
	const int subdivisions = 10;
	const double peak = histogram ? peakSpikeDensity(*histogram) : 0.0;
	for (int band = 0; band < latitudeBands; ++band) {
		const double bottom = std::asin(-1.0 + 2.0 * band / latitudeBands);
		const double top = std::asin(-1.0 + 2.0 * (band + 1) / latitudeBands);
		for (int sector = 0; sector < sectors; ++sector) {
			if (histogram)
				patchColor(*histogram, projectedMarks ? sector : band * sectors + sector, peak);
			for (int row = 0; row < subdivisions; ++row) {
				glBegin(GL_QUAD_STRIP);
				for (int col = 0; col <= subdivisions; ++col) {
					const double angle = (sector + col / double(subdivisions)) * 2.0 * pi / sectors;
					for (int side = 0; side < 2; ++side) {
						const double lat = bottom + (top - bottom) * (row + side) / subdivisions;
						const icVector3 normal(std::cos(lat) * std::cos(angle), std::sin(lat), std::cos(lat) * std::sin(angle));
						drawVertex(radius * normal, normal);
					}
				}
				glEnd();
			}
		}
	}
}

void drawSpikeMesh(const Polyhedron* mesh, const SpikeHistogram* histogram)
{
	const double peak = histogram ? peakSpikeDensity(*histogram) : 0.0;
	glBegin(GL_TRIANGLES);
	visitSurfaceTriangles(mesh, [&](const MeshTriangle& triangle) {
		if (histogram)
			patchColor(*histogram, triangle.patch, peak);
		for (int i = 0; i < 3; ++i)
			drawVertex(triangle.points[i], triangle.normals[i]);
	});
	glEnd();
}

void drawSpikeMesh(const TriMesh& mesh, const icVector3& center,
	const SpikeHistogram* histogram, bool projectedMarks)
{
	const double peak = histogram ? peakSpikeDensity(*histogram) : 0.0;
	glBegin(GL_TRIANGLES);
	visitSurfaceTriangles(mesh, center, [&](const MeshTriangle& triangle) {
		if (histogram) {
			int patch = triangle.patch;
			if (projectedMarks) {
				const auto& p = triangle.points;
				const icVector3 sum = p[0] + p[1] + p[2];
				patch = sectorFor(sum.x, sum.y);
			}
			patchColor(*histogram, patch, peak);
		}
		for (int i = 0; i < 3; ++i)
			drawVertex(triangle.points[i], triangle.normals[i]);
	});
	glEnd();
}
