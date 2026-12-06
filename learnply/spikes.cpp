#include "spikes.h"
#include "polyhedron.h"

std::vector<Spike> placeOnSphere(int count, double radius, double minDist, unsigned seed)
{
	// TODO: random points on the sphere, reject if closer than minDist to an existing spike
	return {};
}

std::vector<Spike> placeOnMesh(Polyhedron* mesh, int count, double minDist, unsigned seed)
{
	// TODO: pick triangles by area / histogram weight, random point inside, normal as direction
	return {};
}

void drawSpikes(const std::vector<Spike>& spikes, double length)
{
	// TODO: drawLineSegment for the stalk + drawSphere for the head
}
