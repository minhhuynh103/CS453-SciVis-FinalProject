#pragma once
// Step 5 (Husain): place spikes on the sphere / virion mesh.
// Paper: Section 4.2 (per-patch histogram), Section 5.1-5.2 (distance rule,
// normals for orientation, bounding-sphere collision checks).
#include "icVector.h"
#include "inflate.h"  // TriMesh: the virion body from Step 4 (vertices + outward normals)
#include <array>
#include <iosfwd>
#include <string>
#include <vector>

class Polyhedron;
struct SpikeMark;

struct Spike
{
	icVector3 pos;  // base of the spike on the surface
	icVector3 dir;  // unit direction, usually the surface normal
	int patch = -1; // surface patch containing the spike base
};

struct SpikePatch
{
	int count = 0;
	double measure = 0.0; // surface area, or sector width in radians for image marks
	double density() const;
};

using SpikeHistogram = std::vector<SpikePatch>;

// Placement returns the number that fit within a bounded search. Distances are
// Euclidean distances between bases in model units. Use the same display length
// for rendering and for spikesOverlap() as placement uses internally.
double spikeDisplayLength(double surfaceRadius);
bool spikesOverlap(const Spike& a, const Spike& b, double length);
std::vector<Spike> placeOnSphere(int count, double radius, double minDist, unsigned seed);
std::vector<Spike> placeOnMesh(Polyhedron* mesh, int count, double minDist, unsigned seed);
std::vector<Spike> placeOnMesh(const TriMesh& mesh, int count, double minDist, unsigned seed);
bool spikeMeshFrame(const Polyhedron* mesh, icVector3& center, double& radius);
bool spikeMeshFrame(const TriMesh& mesh, icVector3& center, double& radius);
void drawSpikes(const std::vector<Spike>& spikes, double length);

SpikeHistogram sphereSpikeHistogram(const std::vector<Spike>& spikes, double radius);
SpikeHistogram meshSpikeHistogram(const Polyhedron* mesh, const std::vector<Spike>& spikes);
// Mesh patches group whole triangles by their centroids. The denominator is
// the sum of their surface areas, in nm^2 for the inflated body.
SpikeHistogram meshSpikeHistogram(const TriMesh& mesh, const std::vector<Spike>& spikes);

// 2D cryo-EM annotations are binned around their outline center in image pixels
// (x right, y down). Each file row gives center_x,center_y,x,y. Positions at the
// center have no sector and are ignored. Axis is unused; placement uses normals.
SpikeHistogram imageSpikeHistogram();
void addSpikeMarks(SpikeHistogram& histogram, const std::vector<SpikeMark>& marks,
	const icVector2& outlineCenter);
// Minh's aligned annotations are 2D positions in nm, with y up and the ellipse
// center at the origin. Each sector summarizes a projection (marks per radian).
void addAlignedSpikeMarks(SpikeHistogram& histogram, const std::vector<icVector2>& marks);
bool readSpikeMarks(std::istream& input, SpikeHistogram& histogram, std::string& error);
SpikeHistogram syntheticSpikeMarks();

double peakSpikeDensity(const SpikeHistogram& histogram);
std::array<float, 3> spikeDensityColor(double density, double maximum);
// A projected image histogram is displayed as longitude sectors on the sphere.
void drawSpikeSphere(double radius, const SpikeHistogram* histogram, bool projectedMarks);
void drawSpikeMesh(const Polyhedron* mesh, const SpikeHistogram* histogram);
void drawSpikeMesh(const TriMesh& mesh, const icVector3& center,
	const SpikeHistogram* histogram, bool projectedMarks);
