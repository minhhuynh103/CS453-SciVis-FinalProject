#include "spikes.h"

std::vector<Spike> placeOnSphere(int count, double radius, double minDist, unsigned seed)
{
	// TODO: random points on the sphere, reject if closer than minDist to an existing spike
	return {};
}

std::vector<Spike> placeOnMesh(const TriMesh& mesh, int count, double minDist, unsigned seed)
{
	// TODO: pick triangles by area / histogram weight, random point inside, normal as direction
	return {};
}

void drawSpikes(const std::vector<Spike>& spikes, double length)
{
	// TODO: drawLineSegment for the stalk + drawSphere for the head
}
